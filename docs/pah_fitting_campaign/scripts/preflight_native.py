#!/usr/bin/env python3
"""Read-only native PAH input audit. It never authorizes fitting or changes inputs.

HDF5 reads are limited to cell/gene/guide metadata, program usage/loadings and
guide assignments. RNA X/count matrices are inspected for shape only, never read.
Output must be a new directory. Historical mismatches require a reviewed release.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import sys
from datetime import datetime, timezone

import h5py
import numpy as np
import scipy
from scipy import sparse

MAX_VECTOR_VALUES = 200_000
MAX_MATRIX_ELEMENTS = 5_000_000
MAX_ANNOTATION_ROWS = 200_000
MAX_ANNOTATION_BYTES = 64 * 1024 * 1024
CORE_IDS = ("selected_cnmf_h5mu", "combined_cnmf_input")
ANNOTATION_ID = "annotated_cell_assignments"
ALL_CELLS = "__all_cells__"
AUDITED_COVARIATES = (
    "pct_counts_mt", "pct_counts_ribo", "total_counts", "n_genes_by_counts",
    "n_assigned_guides", "total_guide_umis",
)
COVERAGE_COLUMNS = [
    "mouse_id", "subtype", "target_symbol", "coverage_status", "n_cells",
    "n_exposed", "n_nonexposed", "n_ntc_only", "n_exposed_with_ntc",
    "n_exposed_with_other_active_targets", "n_nonexposed_with_active_targets",
]


class ValidationError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise ValidationError(message)


def text_scalar(value):
    if isinstance(value, (bytes, np.bytes_)):
        return bytes(value).decode("utf-8", errors="strict")
    if isinstance(value, (str, np.str_)):
        return str(value)
    raise ValidationError(f"Expected a string label, found {type(value).__name__}; no coercion applied")


def numeric_array(value, context):
    result = np.asarray(value)
    require(result.dtype.kind in "biuf", f"{context}: expected real numeric data")
    return result


def read_vector(node, context):
    """Decode AnnData datasets and categorical arrays without string coercion."""
    if isinstance(node, h5py.Dataset):
        require(node.ndim == 1, f"{context}: expected a 1-D vector")
        require(node.size <= MAX_VECTOR_VALUES, f"{context}: metadata exceeds bounded-read limit")
        values = node[()]
        if values.dtype.kind in "SO U".replace(" ", ""):
            return np.asarray([text_scalar(v) for v in values], dtype=object)
        return np.asarray(values)
    require(isinstance(node, h5py.Group), f"{context}: unsupported HDF5 node")
    encoding = node.attrs.get("encoding-type", "")
    encoding = text_scalar(encoding) if isinstance(encoding, (str, bytes, np.str_, np.bytes_)) else ""
    require(encoding == "categorical" or {"codes", "categories"}.issubset(node.keys()),
            f"{context}: unsupported metadata encoding {encoding!r}")
    codes = read_vector(node["codes"], context + "/codes")
    categories = read_vector(node["categories"], context + "/categories")
    require(codes.dtype.kind in "iu", f"{context}: categorical codes must be integers")
    require(np.all((codes >= -1) & (codes < len(categories))), f"{context}: invalid categorical code")
    return np.asarray([None if c == -1 else categories[int(c)] for c in codes], dtype=object)


def string_vector(node, context, unique=False):
    values = read_vector(node, context)
    require(not any(v is None for v in values), f"{context}: missing categorical labels")
    result = np.asarray([text_scalar(v) for v in values], dtype=object)
    require(all(v != "" for v in result), f"{context}: empty labels")
    if unique:
        require(len(set(result.tolist())) == len(result), f"{context}: duplicate labels")
    return result


def frame_index(group, context):
    require(isinstance(group, h5py.Group), f"{context}: dataframe group missing")
    name = group.attrs.get("_index", "_index")
    name = text_scalar(name)
    require(name in group, f"{context}: explicit index dataset {name!r} missing")
    return string_vector(group[name], context + "/" + name, unique=True)


def matrix_shape(node, context):
    if isinstance(node, h5py.Dataset):
        shape = tuple(node.shape)
    elif isinstance(node, h5py.Group):
        require("shape" in node.attrs, f"{context}: sparse shape metadata missing")
        raw = np.asarray(node.attrs["shape"])
        require(raw.dtype.kind in "iu" and raw.shape == (2,), f"{context}: invalid sparse shape")
        shape = tuple(int(x) for x in raw)
    else:
        raise ValidationError(f"{context}: unsupported matrix node")
    require(len(shape) == 2 and all(x >= 0 for x in shape), f"{context}: expected a 2-D matrix")
    return shape


def read_matrix(node, context):
    shape = matrix_shape(node, context)
    require(shape[0] * shape[1] <= MAX_MATRIX_ELEMENTS, f"{context}: matrix exceeds bounded-read limit")
    if isinstance(node, h5py.Dataset):
        return numeric_array(node[()], context)
    encoding = text_scalar(node.attrs.get("encoding-type", ""))
    require(encoding in {"csr_matrix", "csc_matrix"}, f"{context}: unsupported matrix encoding {encoding!r}")
    require({"data", "indices", "indptr"}.issubset(node.keys()), f"{context}: sparse arrays missing")
    for key in ("data", "indices", "indptr"):
        require(isinstance(node[key], h5py.Dataset) and node[key].ndim == 1,
                f"{context}/{key}: expected vector dataset")
        require(node[key].size <= MAX_MATRIX_ELEMENTS + 1, f"{context}/{key}: sparse data exceeds bound")
    data = numeric_array(node["data"][()], context)
    indices = node["indices"][()]
    indptr = node["indptr"][()]
    require(indices.dtype.kind in "iu" and indptr.dtype.kind in "iu", f"{context}: sparse indices must be integers")
    require(len(data) == len(indices), f"{context}: sparse data/indices size mismatch")
    outer, inner = shape if encoding == "csr_matrix" else shape[::-1]
    require(len(indptr) == outer + 1, f"{context}: indptr length mismatch")
    require(indptr[0] == 0 and indptr[-1] == len(data) and np.all(np.diff(indptr.astype(np.int64)) >= 0),
            f"{context}: invalid indptr")
    require(np.all(indices >= 0) and np.all(indices < inner), f"{context}: sparse indices out of bounds")
    constructor = sparse.csr_matrix if encoding == "csr_matrix" else sparse.csc_matrix
    return constructor((data, indices, indptr), shape=shape).toarray()


def hash_labels(values):
    payload = json.dumps(list(values), ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def hash_array(values):
    values = np.asarray(values)
    digest = hashlib.sha256()
    digest.update(json.dumps({"shape": list(values.shape), "dtype": values.dtype.str}, sort_keys=True).encode())
    digest.update(np.ascontiguousarray(values).tobytes())
    return digest.hexdigest()


def file_hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def equal_labels(a, b, message):
    require(a.shape == b.shape and np.array_equal(a, b), message)


def select_node(group, candidates, context):
    for path in candidates:
        if path in group:
            return group[path], path
    raise ValidationError(f"{context}: none of the explicit supported keys exists: {candidates}")


def read_guides(modality, context):
    node, key = select_node(modality, ["obsm/guide_assignment", "obsm/guide_assignments"], context)
    values = read_matrix(node, context + "/" + key)
    require(np.isfinite(values).all() and np.all((values == 0) | (values == 1)),
            f"{context}: guide assignment must be exactly binary; values were not coerced")
    names = string_vector(modality["uns/guide_names"], context + "/guide_names", unique=True)
    targets = string_vector(modality["uns/guide_targets"], context + "/guide_targets")
    require(values.shape[1] == len(names) == len(targets), f"{context}: guide-column metadata mismatch")
    return values, names, targets, key


def check_gene_ids(raw, rna, genes):
    require("var/gene_ids" in raw and "var/gene_ids" in rna,
            "RNA gene_ids metadata missing; gene identity cannot be verified")
    raw_ids = string_vector(raw["var/gene_ids"], "raw.var/gene_ids")
    selected_ids = string_vector(rna["var/gene_ids"], "selected.rna.var/gene_ids")
    equal_labels(raw_ids, selected_ids, "Raw and selected RNA gene_ids/order differ")
    require(len(raw_ids) == len(genes), "RNA gene_ids length mismatch")
    return hash_labels(raw_ids)


def resolve_loading_axis(loading_genes, rna, genes):
    """Resolve exact feature IDs first, then unambiguous symbols/Ensembl IDs."""
    index_map = {name: i for i, name in enumerate(genes)}
    alternatives = {}
    for column in ("symbol", "gene_ids"):
        key = "var/" + column
        if key not in rna:
            continue
        values = string_vector(rna[key], "selected.rna/" + key)
        require(len(values) == len(genes), f"RNA {column} axis length mismatch")
        lookup = {}
        for i, value in enumerate(values):
            lookup.setdefault(value, set()).add(i)
        alternatives[column] = lookup
    indices, methods = [], []
    for name in loading_genes:
        if name in index_map:
            indices.append(index_map[name])
            methods.append("var_index")
            continue
        hits = set()
        matching_columns = []
        for column, lookup in alternatives.items():
            if name in lookup:
                hits.update(lookup[name])
                matching_columns.append(column)
        require(len(hits) == 1,
                f"Loadings gene label {name!r} has {len(hits)} exact RNA-axis matches; explicit axis mapping required")
        indices.append(next(iter(hits)))
        methods.append("+".join(matching_columns))
    require(len(set(indices)) == len(indices), "Multiple loadings labels map to one RNA feature; explicit axis mapping required")
    return indices, {name: methods.count(name) for name in sorted(set(methods))}


def validate_covariates(raw, rna, programs, n_cells):
    report = {"authoritative_source": "combined_cnmf_input.obs", "fields": {}, "selected_metadata_differences": []}
    for column in AUDITED_COVARIATES:
        key = "obs/" + column
        require(key in raw, f"Required first-stage covariate missing from raw input: {column}")
        values = numeric_array(read_vector(raw[key], "raw/" + key), "raw/" + key)
        require(values.shape == (n_cells,), f"Raw covariate {column} length mismatch")
        require(np.isfinite(values).all() and np.all(values >= 0), f"Raw covariate {column} must be finite and nonnegative")
        details = {"dtype": values.dtype.str, "min": float(values.min()), "max": float(values.max()), "sha256": hash_array(values), "selected_comparisons": {}}
        for label, group in (("rna", rna), ("cNMF", programs)):
            if key not in group:
                details["selected_comparisons"][label] = {"status": "absent; raw metadata remains authoritative"}
                continue
            current = numeric_array(read_vector(group[key], f"selected.{label}/" + key), f"selected.{label}/" + key)
            require(current.shape == (n_cells,), f"Selected {label} covariate {column} length mismatch")
            require(np.isfinite(current).all() and np.all(current >= 0), f"Selected {label} covariate {column} must be finite and nonnegative")
            same = np.array_equal(values, current)
            comparison = {"status": "exact_match" if same else "different; raw metadata remains authoritative", "dtype": current.dtype.str}
            if not same:
                comparison.update({"n_different": int(np.sum(values != current)), "max_absolute_difference": float(np.max(np.abs(values.astype(float) - current.astype(float))))})
                report["selected_metadata_differences"].append({"column": column, "modality": label, **comparison})
            details["selected_comparisons"][label] = comparison
        report["fields"][column] = details
    return report


def validate_core(selected_path, raw_path, expected):
    checks = {}
    with h5py.File(selected_path, "r") as selected, h5py.File(raw_path, "r") as raw:
        require("mod/rna" in selected and "mod/cNMF" in selected, "Selected H5MU lacks mod/rna or mod/cNMF")
        rna, programs = selected["mod/rna"], selected["mod/cNMF"]
        raw_cells = frame_index(raw["obs"], "raw.obs")
        rna_cells = frame_index(rna["obs"], "selected.rna.obs")
        program_cells = frame_index(programs["obs"], "selected.cNMF.obs")
        equal_labels(raw_cells, rna_cells, "Raw and selected RNA cell identity/order differ")
        equal_labels(raw_cells, program_cells, "RNA and cNMF cell identity/order differ")
        require(len(raw_cells) == expected["cells"], "Historical combined cell count differs; require new release review")
        genes = frame_index(raw["var"], "raw.var")
        equal_labels(genes, frame_index(rna["var"], "selected.rna.var"), "Raw and selected RNA gene symbols/order differ")
        if "rna_genes" in expected:
            require(len(genes) == expected["rna_genes"], "Historical RNA gene count differs; require new release review")
        require(matrix_shape(raw["X"], "raw.X") == (len(raw_cells), len(genes)), "Raw X shape metadata mismatch")
        require(matrix_shape(rna["X"], "selected.rna.X") == (len(raw_cells), len(genes)), "Selected RNA X shape metadata mismatch")
        gene_ids_hash = check_gene_ids(raw, rna, genes)
        program_ids = frame_index(programs["var"], "selected.cNMF.var")
        usage = read_matrix(programs["X"], "selected.cNMF.X")
        require(usage.shape == (len(raw_cells), expected["programs"]), "Historical program dimensions differ; require new release review")
        require(len(program_ids) == usage.shape[1], "Program labels/usage shape mismatch")
        require(np.isfinite(usage).all() and np.all(usage >= 0), "Usage must be nonnegative and finite")
        require(np.all(usage.sum(axis=1) > 0), "Usage contains an all-zero cell")
        loadings = read_matrix(programs["varm/loadings"], "selected.cNMF.varm/loadings")
        loading_genes = string_vector(programs["uns/var_names"], "selected.cNMF.uns/var_names", unique=True)
        require(loadings.shape == (len(program_ids), len(loading_genes)),
                "Loadings must have program rows and explicitly named gene columns; no transpose inferred")
        require(np.isfinite(loadings).all(), "Loadings contain nonfinite values")
        loading_indices, loading_mapping_methods = resolve_loading_axis(loading_genes, rna, genes)
        assignment, guides, targets, assignment_key = read_guides(programs, "selected.cNMF")
        raw_assignment, raw_guides, raw_targets, raw_key = read_guides(raw, "raw")
        equal_labels(guides, raw_guides, "Raw and selected guide IDs/order differ")
        equal_labels(targets, raw_targets, "Raw and selected guide-target mapping/order differ")
        require(assignment.shape == (len(raw_cells), expected["guide_features"]),
                "Historical guide assignment dimensions differ; require new release review")
        require(np.array_equal(assignment, raw_assignment), "Raw and selected guide assignments differ")
        require(np.all(assignment.sum(axis=1) > 0), "Guide-positive input has zero-assignment cells")
        control = expected.get("control_target", "non-targeting")
        require(set(targets) == set(expected["target_symbols"]) | {control},
                "Historical target symbols differ; require new release review")
        mice = string_vector(raw["obs/sample_id"], "raw.obs/sample_id")
        require(len(mice) == len(raw_cells), "Mouse metadata length mismatch")
        equal_labels(mice, string_vector(rna["obs/sample_id"], "selected.rna.obs/sample_id"), "Selected RNA mouse labels differ")
        equal_labels(mice, string_vector(programs["obs/sample_id"], "selected.cNMF.obs/sample_id"), "Selected cNMF mouse labels differ")
        actual_counts = {mouse: int(np.sum(mice == mouse)) for mouse in sorted(set(mice))}
        require(actual_counts == expected["mice_counts"], "Historical mouse cell counts differ; require new release review")
        require(all(cell.startswith(mouse + ":") for cell, mouse in zip(raw_cells, mice)),
                "Global cell IDs do not match exact sample_id:barcode convention")
        if "obs/barcode" in raw:
            barcodes = string_vector(raw["obs/barcode"], "raw.obs/barcode")
            equal_labels(raw_cells, np.asarray([m + ":" + b for m, b in zip(mice, barcodes)], dtype=object),
                         "Stored barcode/sample mapping does not reconstruct global cell IDs")
        if "obs/n_assigned_guides" in raw:
            totals = numeric_array(read_vector(raw["obs/n_assigned_guides"], "raw.obs/n_assigned_guides"), "assigned guide totals")
            require(totals.shape == (len(raw_cells),) and np.array_equal(totals, assignment.sum(axis=1)),
                    "Stored n_assigned_guides disagrees with assignment matrix")
        covariate_checks = validate_covariates(raw, rna, programs, len(raw_cells))
        if "uns/target_names" in raw and "obsm/target_assignments" in raw:
            target_names = string_vector(raw["uns/target_names"], "raw.uns/target_names", unique=True)
            observed_union = read_matrix(raw["obsm/target_assignments"], "raw.obsm/target_assignments")
            require(set(target_names) == set(targets), "Stored target union names differ from guide target labels")
            expected_union = np.column_stack([np.any(assignment[:, targets == t] > 0, axis=1) for t in target_names])
            require(np.array_equal(observed_union, expected_union), "Stored target unions disagree with guide assignments")
        normalized = np.maximum(usage.astype(float), 1e-8)
        normalized /= normalized.sum(axis=1, keepdims=True)
        checks = {
            "cells": len(raw_cells), "rna_genes": len(genes), "programs": len(program_ids),
            "guides": len(guides), "mice_counts": actual_counts,
            "target_symbols": sorted(set(targets)), "guide_counts_by_target": {t: int(np.sum(targets == t)) for t in sorted(set(targets))},
            "cell_order_sha256": hash_labels(raw_cells), "gene_order_sha256": hash_labels(genes),
            "gene_ids_sha256": gene_ids_hash, "program_ids": program_ids.tolist(),
            "program_order_sha256": hash_labels(program_ids), "guide_order_sha256": hash_labels(guides),
            "guide_target_mapping_sha256": hash_labels(targets),
            "usage_hash": hash_array(usage), "floor_1e8_row_normalized_usage_hash": hash_array(normalized),
            "loadings_hash": hash_array(loadings), "loadings_shape": list(loadings.shape),
            "loadings_gene_order_sha256": hash_labels(loading_genes),
            "loadings_resolved_RNA_feature_order_sha256": hash_labels([genes[i] for i in loading_indices]),
            "loadings_axis_mapping_methods": loading_mapping_methods,
            "loadings_gene_order_equals_RNA": np.array_equal(loading_genes, genes),
            "guide_assignment_hash": hash_array(assignment),
            "selected_assignment_key": assignment_key, "raw_assignment_key": raw_key,
            "whole_RNA_X_or_counts_read": False,
            "historical_shape_match_is_producer_identity_verification": False,
            "covariate_checks": covariate_checks,
        }
        checks["loadings_gene_order_equals_RNA"] = bool(checks["loadings_gene_order_equals_RNA"])
        return checks, {"cells": raw_cells, "mice": mice, "assignment": assignment, "guide_targets": targets}


def validate_annotation(path, cells, spec):
    open_fn = gzip.open if path.name.endswith(".gz") else open
    with open_fn(path, "rb") as handle:
        content = handle.read(MAX_ANNOTATION_BYTES + 1)
    require(len(content) <= MAX_ANNOTATION_BYTES, "Annotation exceeds bounded decompressed size")
    reader = csv.DictReader(io.StringIO(content.decode("utf-8-sig"), newline=""))
    require(reader.fieldnames is not None and len(set(reader.fieldnames)) == len(reader.fieldnames),
            "Annotation has missing/duplicate column headers")
    keys = [spec["cell_id_column"], spec["label_column"], spec["cluster_column"]]
    require(set(keys).issubset(reader.fieldnames), "Annotation missing explicit cell_id/label/cluster headers; no index-header repair applied")
    rows = []
    for row in reader:
        require(len(rows) < MAX_ANNOTATION_ROWS, "Annotation exceeds row bound")
        require(None not in row and all(row[k] is not None and row[k] != "" for k in keys), "Malformed or empty annotation field")
        rows.append(row)
    ids = [r[keys[0]] for r in rows]
    require(len(ids) == len(set(ids)), "Annotation cell_id is not one-to-one")
    require(set(ids) == set(cells), "Annotation must cover exactly the selected cell IDs without extras")
    by_id = {r[keys[0]]: r for r in rows}
    labels = np.asarray([by_id[cell][keys[1]] for cell in cells], dtype=object)
    clusters = np.asarray([by_id[cell][keys[2]] for cell in cells], dtype=object)
    label_mask = labels == spec["arterial_label"]
    cluster_mask = clusters == spec["arterial_cluster"]
    require(np.array_equal(label_mask, cluster_mask), "Arterial label and designated Leiden cluster disagree; aCap is not arterial")
    if "arterial_cells" in spec:
        require(int(label_mask.sum()) == spec["arterial_cells"], "Historical arterial count differs; require new annotation release review")
    return {
        "rows": len(rows), "cell_ID_coverage_exact": True, "source_row_order_equals_selected": ids == list(cells),
        "labels_by_cell_hash": hash_labels(labels), "clusters_by_cell_hash": hash_labels(clusters),
        "arterial_cells": int(label_mask.sum()), "arterial_label": spec["arterial_label"],
        "arterial_cluster": spec["arterial_cluster"], "counts_by_subtype": {s: int(np.sum(labels == s)) for s in sorted(set(labels))},
    }, labels


def coverage_rows(core, expected, labels, annotation_spec):
    arterial = annotation_spec["arterial_label"]
    subtypes = [ALL_CELLS] + sorted((set(labels) if labels is not None else set()) | {arterial})
    rows = []
    if core is not None:
        assignment, guide_targets = core["assignment"], core["guide_targets"]
        target_union = {t: np.any(assignment[:, guide_targets == t] > 0, axis=1) for t in expected["target_symbols"]}
        active_count = np.sum(np.column_stack(list(target_union.values())), axis=1)
        ntc = np.any(assignment[:, guide_targets == expected.get("control_target", "non-targeting")] > 0, axis=1)
        ntc_only = ntc & (active_count == 0)
    for mouse in expected["mice_counts"]:
        for subtype in subtypes:
            status = "validated" if core is not None and (subtype == ALL_CELLS or labels is not None) else ("core_unavailable" if core is None else "annotation_unavailable")
            mask = None if core is None else ((core["mice"] == mouse) & ((labels == subtype) if subtype != ALL_CELLS and labels is not None else (subtype == ALL_CELLS)))
            for target in expected["target_symbols"]:
                row = {"mouse_id": mouse, "subtype": subtype, "target_symbol": target, "coverage_status": status}
                row.update({column: None for column in COVERAGE_COLUMNS[4:]})
                if status == "validated":
                    exposed = target_union[target]
                    row.update({
                        "n_cells": int(mask.sum()), "n_exposed": int(np.sum(mask & exposed)),
                        "n_nonexposed": int(np.sum(mask & ~exposed)), "n_ntc_only": int(np.sum(mask & ntc_only)),
                        "n_exposed_with_ntc": int(np.sum(mask & exposed & ntc)),
                        "n_exposed_with_other_active_targets": int(np.sum(mask & exposed & (active_count > 1))),
                        "n_nonexposed_with_active_targets": int(np.sum(mask & ~exposed & (active_count > 0))),
                    })
                rows.append(row)
    return rows


def resolve_path(documented, native_base, relocation):
    require(isinstance(documented, str), "Artifact path must be a string")
    path = Path(documented)
    require(path.is_absolute(), f"Artifact path is not absolute: {documented}")
    if relocation is not None:
        try:
            return relocation / path.relative_to(native_base)
        except ValueError:
            pass
    return path


def run_preflight(contract_path, output, relocation=None, full_hash=False):
    contract_bytes = contract_path.read_bytes()
    contract = json.loads(contract_bytes)
    expected = contract["preflight_expected"]
    required_keys = {"cells", "programs", "guide_features", "mice_counts", "target_symbols"}
    require(required_keys.issubset(expected), "Contract preflight_expected missing required keys")
    for key in ("cells", "programs", "guide_features"):
        require(type(expected[key]) is int and expected[key] > 0, f"Contract {key} must be a positive integer")
    require(expected["mice_counts"] and all(isinstance(k, str) and type(v) is int and v >= 0 for k, v in expected["mice_counts"].items()), "Invalid contract mice_counts")
    require(sum(expected["mice_counts"].values()) == expected["cells"], "Contract mouse totals differ from cells")
    require(expected["target_symbols"] and all(isinstance(v, str) and v for v in expected["target_symbols"]) and len(set(expected["target_symbols"])) == len(expected["target_symbols"]), "Contract target symbols must be unique nonempty strings")
    require(expected.get("control_target", "non-targeting") not in expected["target_symbols"], "Control must not be listed as a biological target")
    annotation_spec = {"cell_id_column": "cell_id", "label_column": "cell_annotation", "cluster_column": "leiden", "arterial_label": "Arterial endothelial cells", "arterial_cluster": "7"}
    annotation_spec.update(contract.get("annotation_expected", {}))
    for key in ("cell_id_column", "label_column", "cluster_column", "arterial_label", "arterial_cluster"):
        require(isinstance(annotation_spec[key], str), f"Annotation contract {key} must be an exact string")
    base = Path(contract["native_base_path"])
    require(base.is_absolute(), "native_base_path must be absolute")
    if relocation is not None:
        require(relocation.is_absolute(), "--base-root must be an absolute explicit relocation")
    artifacts = contract["artifacts"]
    require(len({a["artifact_id"] for a in artifacts}) == len(artifacts), "Duplicate contract artifact IDs")
    # This is the sole creation step before writing audit outputs; never reuse a directory.
    output.mkdir(parents=True, exist_ok=False)
    inventory, paths = [], {}
    for item in artifacts:
        record = {"artifact_id": item["artifact_id"], "documented_path": item["sherlock_path"], "required_for": item.get("required_for", []), "current_existence_checked": False}
        if "{" in item["sherlock_path"] or "}" in item["sherlock_path"]:
            record["status"] = "template_not_expanded"
        else:
            try:
                path = resolve_path(item["sherlock_path"], base, relocation)
                paths[item["artifact_id"]] = path
                record.update({"resolved_path": str(path), "relocated": str(path) != item["sherlock_path"], "current_existence_checked": True, "exists": path.exists()})
                if path.exists():
                    stat = path.stat()
                    record.update({"status": "exists", "is_file": path.is_file(), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns})
                    if full_hash and path.is_file():
                        record["file_sha256"] = file_hash(path)
                else:
                    record["status"] = "missing"
            except (OSError, ValueError) as exc:
                record.update({"status": "inventory_error", "error": str(exc)})
        inventory.append(record)
    receipt = {
        "schema_version": "1.0.0", "purpose": "read_only_native_input_preflight",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "contract_path": str(contract_path), "contract_sha256": hashlib.sha256(contract_bytes).hexdigest(),
        "script_sha256": file_hash(Path(__file__)),
        "software": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "h5py": h5py.__version__},
        "native_base_path": str(base), "explicit_relocation": None if relocation is None else str(relocation),
        "full_file_hash_requested": full_hash, "artifact_inventory": inventory,
        "input_files_opened_read_only": True, "whole_RNA_X_or_counts_read": False,
        "gates": {"all_cells_input_contract": False, "arterial_input_contract": False, "native_fitting_ready": False},
        "pending_scientific_gates": ["validated native effect SE and covariance compatible with fitter", "exact producer code and dirty-diff provenance", "native/source gene orthology and program-scale mapping", "animal phenotype and sampling design verification"],
        "fitting_status": "NOT_READY; successful input preflight never authorizes native likelihood or full fitting",
        "source_evidence_distinction": "Current path/stat checks are separate from archived notebook observations. Historical dimensions alone do not establish producer identity.",
        "errors": [], "annotation": {"status": "not_checked"},
        "coverage_definitions": {"exposed": "any assigned guide mapped to the row target", "nonexposed": "no guide assigned to that target; may carry other active targets", "ntc_only": "at least one NTC guide and no active target assignment", "coassigned_active_targets": "exposed cells also assigned at least one other distinct active target", "unavailable_counts": "null values become empty TSV fields with coverage_status=annotation_unavailable/core_unavailable; they are not observed zero exposure"},
    }
    core, labels = None, None
    try:
        for aid in CORE_IDS:
            require(aid in paths and paths[aid].is_file(), f"Required core input missing: {aid}")
        receipt["core_checks"], core = validate_core(paths[CORE_IDS[0]], paths[CORE_IDS[1]], expected)
        receipt["gates"]["all_cells_input_contract"] = True
    except (OSError, KeyError, ValueError, TypeError) as exc:
        receipt["errors"].append({"scope": "all_cells_input_contract", "message": str(exc)})
    annotation_invalid = False
    if core is not None:
        annotation_path = paths.get(ANNOTATION_ID)
        if annotation_path is None or not annotation_path.is_file():
            receipt["annotation"]["status"] = "missing; arterial gate blocked, all-cells input inventory remains independent"
        else:
            try:
                info, labels = validate_annotation(annotation_path, core["cells"], annotation_spec)
                receipt["annotation"] = {"status": "validated", **info}
                receipt["gates"]["arterial_input_contract"] = True
            except (OSError, KeyError, ValueError, TypeError, csv.Error, UnicodeError) as exc:
                annotation_invalid = True
                receipt["annotation"]["status"] = "invalid"
                receipt["errors"].append({"scope": "arterial_input_contract", "message": str(exc)})
    rows = coverage_rows(core, expected, labels, annotation_spec)
    with (output / "mouse_target_subtype_coverage.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COVERAGE_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    receipt["coverage_summary"] = {}
    for subtype in (ALL_CELLS, annotation_spec["arterial_label"]):
        subset = [r for r in rows if r["subtype"] == subtype]
        receipt["coverage_summary"][subtype] = {"targets_with_observed_exposed_cells": len({r["target_symbol"] for r in subset if r["coverage_status"] == "validated" and r["n_exposed"] > 0}), "status": "validated" if subset and all(r["coverage_status"] == "validated" for r in subset) else "unavailable"}
    exit_code = 0 if receipt["gates"]["all_cells_input_contract"] and not annotation_invalid else 2
    receipt["preflight_exit_code"] = exit_code
    receipt["exit_code_semantics"] = "0 means all-cells input checks passed; missing annotation can still block arterial gate. Native fitting is always pending. 2 means a data/annotation contract mismatch or missing core input."
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    return exit_code, receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contract", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New directory; existing paths are refused")
    parser.add_argument("--base-root", type=Path, help="Explicit replacement for contract.native_base_path only")
    parser.add_argument("--full-hash", action="store_true", help="Opt in to streaming full input-file hashes")
    args = parser.parse_args(argv)
    try:
        code, receipt = run_preflight(args.contract, args.output, args.base_root, args.full_hash)
    except (OSError, KeyError, ValueError, TypeError) as exc:
        print(f"Preflight could not initialize: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({"receipt": str(args.output / "receipt.json"), "gates": receipt["gates"], "preflight_exit_code": code}))
    return code


if __name__ == "__main__":
    sys.exit(main())
