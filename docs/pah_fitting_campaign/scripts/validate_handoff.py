#!/usr/bin/env python3
"""Validate handoff metadata only; never access Sherlock data or authorize fits."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

import jsonschema

FILES = ['native_data_contract.json', 'campaign_plan.json', 'source_provenance.json', 'fitter_compatibility.json']


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(root):
    schema = json.loads((root / 'schemas/handoff.schema.json').read_text())
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    docs = {}
    for filename in FILES:
        docs[filename] = json.loads((root / filename).read_text())
        validator.validate(docs[filename])
    native, campaign, provenance, fitter = (docs[name] for name in FILES)
    commit = provenance['source_commit']
    require(native['source_commit'] == campaign['source_commit'] == commit, 'Source commits disagree')
    expected = native['preflight_expected']
    require(sum(expected['mice_counts'].values()) == expected['cells'], 'Historical mouse counts do not sum to total')
    require(expected['control_target'] not in expected['target_symbols'], 'NTC is not a biological target')
    aids = [a['artifact_id'] for a in native['artifacts']]
    require(len(aids) == len(set(aids)), 'Artifact IDs are not unique')
    require({'selected_cnmf_h5mu', 'combined_cnmf_input', 'annotated_cell_assignments'}.issubset(aids), 'Core artifact contracts missing')
    for artifact in native['artifacts']:
        namespace = artifact.get('evidence_namespace')
        if namespace:
            require((root / namespace).is_file(), 'Missing evidence namespace: ' + namespace)
    stages = {s['id']: s for s in campaign['stages']}
    require(len(stages) == len(campaign['stages']), 'Stage IDs are not unique')
    visited, visiting = set(), set()

    def visit(sid):
        require(sid in stages, 'Unknown dependency: ' + sid)
        require(sid not in visiting, 'Campaign dependency cycle: ' + sid)
        if sid in visited:
            return
        visiting.add(sid)
        for parent in stages[sid]['depends_on']:
            visit(parent)
        visiting.remove(sid)
        visited.add(sid)

    for sid in stages:
        visit(sid)
    require('correlated_observed_predictive_implementation_verified' in stages['S06_transfer_validation']['exit_gates'], 'Observed-noise predictive gate absent')
    source_ids = set()
    audit_documents = {}
    for kind in ['preprocessing', 'programs', 'statistics']:
        audit = json.loads((root / 'audit' / (kind + '.json')).read_text())
        require(audit.get('sources') and isinstance(audit['sources'], dict), 'Audit source mapping missing: ' + kind)
        audit_documents[kind] = audit
        for sid, record in audit['sources'].items():
            source_ids.add(record['path'])
            blob = record.get('git_blob_sha', record.get('blob'))
            require(isinstance(blob, str) and re.fullmatch('[0-9a-f]{40}', blob), 'Source blob missing: ' + kind + ':' + sid)
            url = record.get('url')
            if url:
                require('/' + commit + '/' in url, 'Source URL is not pinned: ' + url)
    for nb in provenance['notebooks']:
        require(nb['text_mirror_path'] in source_ids, 'Notebook audit absent: ' + nb['text_mirror_path'])
    require(len(expected['target_symbols']) == len(audit_documents['preprocessing']['target_panel']['mouse_gene_symbols']), 'Target-panel length differs')
    require(set(expected['target_symbols']) == set(audit_documents['statistics']['findings']['program_effect']['real_targets']), 'Target panels disagree')
    verified = json.loads((root / 'verification/preflight_native_verification.json').read_text())
    require(verified['exit_code'] == 0 and verified['test_count'] >= 20, 'Preflight verification receipt missing/pending')
    for filename, digest in verified['source_sha256'].items():
        actual = hashlib.sha256((root / 'scripts' / filename).read_bytes()).hexdigest()
        require(actual == digest, 'Tested script changed: ' + filename)
    # All relative links in this entry point must be deliverable files.
    for target in re.findall(r'\]\(([^)]+)\)', (root / 'CODEX_HANDOFF.md').read_text()):
        if '://' not in target and not target.startswith('#'):
            require((root / target.split('#')[0]).is_file(), 'Broken handoff link: ' + target)
    manifest_path = root / 'bundle_manifest.json'
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        for record in manifest['files']:
            rel = Path(record['path'])
            require(not rel.is_absolute() and '..' not in rel.parts, 'Unsafe bundle manifest path')
            actual = hashlib.sha256((root / rel).read_bytes()).hexdigest()
            require(actual == record['sha256'], 'Bundle file hash mismatch: ' + str(rel))
    return {'valid': True, 'core_documents': len(FILES), 'stages': len(stages), 'artifacts': len(aids),
            'notebooks': len(provenance['notebooks']), 'distinct_audited_source_files': len(source_ids),
            'source_commit': commit, 'biological_inputs_verified': False, 'native_fitting_ready': False}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--handoff', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args(argv)
    try:
        report = validate(args.handoff.resolve())
    except (OSError, ValueError, KeyError, TypeError, jsonschema.ValidationError, jsonschema.SchemaError) as exc:
        print(json.dumps({'valid': False, 'error': str(exc)}), file=sys.stderr)
        return 2
    print(json.dumps(report, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
