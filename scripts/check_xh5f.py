#!/usr/bin/env python3
"""Check XH5F files against version 1 of their layout (docs/guide/xh5f-v1.md).

Usage: check_xh5f.py FILE [FILE ...]

Every object of the header must be there, with its type and shape; its values must be among those that the layout allows; and
they must agree with the data: the datasets of the geometry and of the fields, their shapes, the origin and the spacing that
the uniform blocks have twice. It prints a line for each file, then what is wrong in it, and returns 1 if a file is wrong.

A dataset in the root group that the header does not name is told, and is not an error: a program may write its own. So is a
field that no block has, as the other processes may have it.

It needs h5py and numpy. `motion_xh5f_header_mpi_test` writes small files of every sort, for this script and for the tests of
other readers.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from typing import Any

import h5py
import numpy as np

INTEGERS = {"i4": "int32", "i8": "int64", "f8": "float64"}
GEOMETRY = {1: ("origin", "dxdydz"), 2: ("x", "y", "z"), 3: ("nodes",)}
FIELD_TYPES = ("<f8", "<f4", "<i8", "<i4", "<i2", "|i1")
RULE = "<block>-<field>"

# the header: type and shape of every object; the letters are the numbers of blocks, fields, aliases and constants
LAYOUT: dict[str, tuple[str, tuple[int | str, ...]]] = {
    "version": ("i4", ()),
    "time": ("f8", ()),
    "time_iteration": ("i8", ()),
    "time_unit": ("S", ()),
    "length_unit": ("S", ()),
    "rank": ("i4", ()),
    "ranks": ("i4", ()),
    "null_axes": ("i4", (3,)),
    "dataset_rule": ("S", ()),
    "blocks/name": ("S", ("b",)),
    "blocks/kind": ("i4", ("b",)),
    "blocks/level": ("i4", ("b",)),
    "blocks/cells": ("i8", ("b", 3)),
    "blocks/ghosts": ("i4", ("b", 3, 2)),
    "blocks/origin": ("f8", ("b", 3)),
    "blocks/spacing": ("f8", ("b", 3)),
    "fields/name": ("S", ("f",)),
    "fields/center": ("S", ("f",)),
    "fields/components": ("i4", ("f",)),
    "fields/unit": ("S", ("f",)),
    "fields/alias/block": ("S", ("a",)),
    "fields/alias/field": ("S", ("a",)),
    "fields/alias/dataset": ("S", ("a",)),
    "constants/name": ("S", ("c",)),
    "constants/value": ("f8", ("c",)),
}


@dataclass
class Report:
    """What is found in a file.

    Parameters
    ----------
    errors
        What is not as the layout says.
    notes
        What is worth a look, and is not wrong.
    """

    errors: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def need(self, passed: bool, what: str) -> bool:
        """Keep an error if a check fails, and return the outcome."""
        if not passed:
            self.errors.append(what)
        return bool(passed)


def texts(values: np.ndarray) -> list[str]:
    """Return the texts of a dataset without the blanks at their end."""
    return [t.decode("utf-8").rstrip(" ") for t in np.atleast_1d(values)]


def read_header(h5: h5py.File, report: Report) -> tuple[dict[str, Any], dict[str, int]]:
    """Read the header, checking the type and the shape of every object.

    Returns
    -------
    head
        The objects that are as the layout says: arrays, or lists of texts.
    sizes
        The numbers of blocks, fields, aliases and constants, by letter.
    """
    head: dict[str, Any] = {}
    sizes: dict[str, int] = {}
    for name, (kind, shape) in LAYOUT.items():
        path = f"/xh5f/{name}"
        if not report.need(path in h5 and isinstance(h5[path], h5py.Dataset), f"{path}: missing"):
            continue
        dataset = h5[path]
        if not report.need(dataset.shape is not None, f"{path}: empty, not a table without rows"):
            continue
        if kind == "S":
            is_text = dataset.dtype.kind == "S" and h5py.check_string_dtype(dataset.dtype).length is not None
            good = report.need(is_text, f"{path}: {dataset.dtype}, not text of fixed length")
            if good:
                is_blank = dataset.id.get_type().get_strpad() == h5py.h5t.STR_SPACEPAD
                report.need(is_blank, f"{path}: padded with zeros, not with blanks")
        else:
            good = report.need(dataset.dtype == np.dtype(f"<{kind}"), f"{path}: {dataset.dtype}, not {INTEGERS[kind]}")
        if shape and isinstance(shape[0], str) and dataset.shape:
            sizes.setdefault(shape[0], dataset.shape[0])
        expected = tuple(sizes.get(n, -1) if isinstance(n, str) else n for n in shape)
        good = report.need(dataset.shape == expected, f"{path}: shape {dataset.shape}, not {expected}") and good
        if good:
            head[name] = texts(dataset[()]) if kind == "S" else dataset[()]
    return head, sizes


def check_values(head: dict[str, Any], report: Report) -> None:
    """Check the values of the header that the layout limits."""
    ranks, rank = head["ranks"], head["rank"]
    report.need(head["version"] == 1, f"version {head['version']}, not 1")
    report.need(head["dataset_rule"] == [RULE], f"dataset_rule {head['dataset_rule']}, not {RULE}")
    report.need(ranks >= 1 and -1 <= rank < ranks, f"rank {rank} of {ranks}")
    report.need(head["time_iteration"] >= -1, f"time_iteration {head['time_iteration']}")
    report.need(not np.isinf(head["time"]), "time is infinite")
    axes = head["null_axes"]
    report.need(bool(np.isin(axes, (0, 1)).all() or (axes == -1).all()), f"null_axes {axes}")
    for table in ("blocks/name", "constants/name"):
        names = head[table]
        report.need(len(set(names)) == len(names), f"{table}: a name twice")
        report.need(all(names), f"{table}: a blank name")
    rows = list(zip(head["fields/name"], head["fields/center"], head["fields/components"].tolist(), strict=True))
    report.need(len(set(rows)) == len(rows), "fields: a row twice")
    report.need(all(head["fields/name"]), "fields/name: a blank name")
    report.need(bool((head["fields/components"] >= 0).all()), "fields/components: a negative number")
    for name, center, _ in rows:
        if center not in ("Cell", "Node", "Grid"):
            report.notes.append(f"the field {name} has the center {center!r}: its shape is not checked")
    aliases = list(zip(head["fields/alias/block"], head["fields/alias/field"], strict=True))
    report.need(len(set(aliases)) == len(aliases), "fields/alias: a field of a block twice")
    for block, name in aliases:
        report.need(block in head["blocks/name"], f"fields/alias: no block {block!r}")
        report.need(name in head["fields/name"], f"fields/alias: no field {name!r}")


def check_blocks(h5: h5py.File, head: dict[str, Any], report: Report) -> set[str]:
    """Check the table of the blocks, against their geometry. Return the datasets of the geometry."""
    known: set[str] = set()
    for b, name in enumerate(head["blocks/name"]):
        kind, cells, ghosts = (head[f"blocks/{k}"][b] for k in ("kind", "cells", "ghosts"))
        origin, spacing = head["blocks/origin"][b], head["blocks/spacing"][b]
        report.need(head["blocks/level"][b] >= -1, f"{name}: level {head['blocks/level'][b]}")
        report.need(bool((cells >= 1).all()), f"{name}: cells {cells}")
        if not (ghosts == -1).all():
            report.need(bool((ghosts >= 0).all()), f"{name}: ghosts {ghosts.tolist()}")
            report.need(bool((ghosts.sum(axis=1) < cells).all()), f"{name}: no cells but ghosts, {ghosts.tolist()} of {cells}")
        if not report.need(kind in GEOMETRY, f"{name}: kind {kind}"):
            continue
        nodes = tuple(int(n) + 1 for n in cells)
        shapes = {1: [(3,), (3,)], 2: [(n,) for n in nodes], 3: [(*nodes[::-1], 3)]}[int(kind)]
        for part, shape in zip(GEOMETRY[int(kind)], shapes, strict=True):
            dataset = f"{name}-{part}"
            known.add(dataset)
            if report.need(dataset in h5, f"{dataset}: missing"):
                found = h5[dataset]
                report.need(found.dtype == np.dtype("<f8"), f"{dataset}: {found.dtype}, not float64")
                report.need(found.shape == shape, f"{dataset}: shape {found.shape}, not {shape}")
        if kind == 1:
            report.need(bool((spacing > 0).all()), f"{name}: spacing {spacing}")
            for values, part in ((origin, "origin"), (spacing, "dxdydz")):
                dataset = f"{name}-{part}"
                if dataset in h5 and h5[dataset].shape == (3,):
                    same = np.array_equal(h5[dataset][()][::-1], values)
                    report.need(same, f"{name}: {values} in the header, {dataset} has (z, y, x) {h5[dataset][()]}")
        else:
            empty = np.isnan(origin).all() and np.isnan(spacing).all()
            report.need(bool(empty), f"{name}: not uniform, with an origin or a spacing")
    return known


def check_fields(h5: h5py.File, head: dict[str, Any], report: Report) -> set[str]:
    """Check the datasets of the fields. Return their names."""
    known: set[str] = set()
    columns = (head[f"fields/alias/{k}"] for k in ("block", "field", "dataset"))
    alias = {(block, name): dataset for block, name, dataset in zip(*columns, strict=True)}
    for (block, name), dataset in alias.items():
        report.need(dataset in h5, f"{dataset}: missing, the alias of {name} of {block}")
        report.need(dataset != f"{block}-{name}", f"{dataset}: an alias that follows the rule")
    rows = list(zip(head["fields/name"], head["fields/center"], head["fields/components"].tolist(), strict=True))
    for name in dict.fromkeys(head["fields/name"]):
        mine = [row[1:] for row in rows if row[0] == name]  # a field may have more rows: a dataset is like one of them
        found_in = 0
        for b, block in enumerate(head["blocks/name"]):
            dataset = alias.get((block, name), f"{block}-{name}")
            if dataset not in h5:
                continue
            found_in += 1
            known.add(dataset)
            cells = tuple(int(n) for n in head["blocks/cells"][b][::-1])
            shapes = []
            for center, components in mine:
                base = {"Cell": cells, "Node": tuple(n + 1 for n in cells), "Grid": (1, 1, 1)}.get(center)
                if base is None:
                    break
                shapes.append((*base, components) if components else base)
                if center == "Grid" and not components:
                    shapes.append((1,))  # saved from a number, not from an array
            else:
                report.need(h5[dataset].shape in shapes, f"{dataset}: shape {h5[dataset].shape}, not {shapes}")
            kind = h5[dataset].dtype.str
            report.need(kind in FIELD_TYPES, f"{dataset}: {h5[dataset].dtype} is not a type of the layout")
        if found_in == 0:
            report.notes.append(f"no block has the field {name}")
    return known


def check_file(filename: str) -> Report:
    """Check a file.

    Parameters
    ----------
    filename
        Name of the file.

    Returns
    -------
    Report
        What is wrong in it, and what is worth a look.
    """
    report = Report()
    with h5py.File(filename, "r") as h5:
        if not report.need("xh5f" in h5, "no header: written before version 1, or without set_metadata"):
            return report
        head, _ = read_header(h5, report)
        if len(head) < len(LAYOUT):
            return report
        check_values(head, report)
        known = check_blocks(h5, head, report) | check_fields(h5, head, report) | {"xh5f"}
        others = sorted(set(h5) - known)
        if others:
            more = ", ..." if len(others) > 5 else ""
            report.notes.append(f"{len(others)} objects that the header does not name: {', '.join(others[:5])}{more}")
        nb, nf, nc = (len(head[f"{k}/name"]) for k in ("blocks", "fields", "constants"))
        whole = "all the processes" if head["rank"] == -1 else f"process {head['rank']} of {head['ranks']}"
        report.notes.insert(0, f"{nb} blocks, {nf} fields, {nc} constants, {whole}")
    return report


def main(filenames: list[str]) -> int:
    """Check some files, print what is found, and return the status of the script."""
    if not filenames or filenames[0] in ("-h", "--help"):
        print(__doc__)
        return 0 if filenames else 2
    wrong = 0
    for filename in filenames:
        try:
            report = check_file(filename)
        except OSError as error:
            report = Report(errors=[f"cannot be read: {error}"])
        wrong += bool(report.errors)
        print(f"{'WRONG' if report.errors else 'ok   '} {filename}{': ' + report.notes[0] if report.notes else ''}")
        for line in report.errors:
            print(f"      error: {line}")
        for line in report.notes[1:]:
            print(f"      note: {line}")
    print(f"{len(filenames) - wrong} of {len(filenames)} files as the layout says")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
