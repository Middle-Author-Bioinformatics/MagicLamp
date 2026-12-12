"""AMR reporting must distinguish family evidence, broad domains, and missing assays."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from latest import amr, engine, io
from latest.models import load_models
from latest.registry import resolve_name


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


class PanelTests(unittest.TestCase):
    def test_panel_covers_attachment_without_inventing_specificity(self):
        config = amr.panel()
        self.assertEqual(len(config['targets']), 41)
        self.assertEqual(resolve_name('amr'), 'AMRGenie')
        models, _ = load_models('AMRGenie')
        self.assertEqual(len(models), 53)
        self.assertEqual(sum(m.properties['evidence_type'] == 'amr_family' for m in models), 27)
        self.assertEqual(sum(m.properties['evidence_type'] == 'regulatory_context' for m in models), 7)
        # Important naming collision: the generic NCBI DfrA model is not S. aureus DfrS1.
        self.assertNotIn('NF000330.1', {m.model_id for m in models})
        specific = {t for m in models for t in m.properties['specific_targets']}
        self.assertFalse({'dfrA/dfrS1', 'dfrB (native S. aureus)', 'poxtA', 'erm(T)', 'vga(A)',
                          'tet(O)', 'dfrK', 'msr(B)', '23S rRNA'} & specific)
        known = {t['target'] for t in config['targets']}
        for m in models:
            self.assertTrue(set(m.properties['targets']) <= known)
            self.assertTrue(m.properties['source_url'].startswith('https://'))
            if m.policy == 'ga':
                self.assertEqual(m.category, 'context_domains')
                self.assertEqual(m.properties['specific_targets'], [])

    def test_parent_resolution_is_local_and_preserves_siblings_and_domains(self):
        models, _ = load_models('AMRGenie')
        by = {m.model_id: m for m in models}
        parent, k, l = 'NF012175.1', 'NF012183.0', 'NF012185.0'
        hits = [dict(target=p, model=by[m]) for p, m in
                [('one',parent), ('one',k), ('one',l), ('two',parent)]]
        result = amr.resolve_parents(hits)
        self.assertEqual([(r['target'],r['model'].model_id) for r in result],
                         [('one',k),('one',l),('two',parent)])
        self.assertEqual(len(hits), 4)

    def test_split_components_do_not_become_a_fusion_and_counts_are_distinct(self):
        models, _ = load_models('AMRGenie')
        models = [m for m in models if m.model_id in {'NF000507.1','NF000508.1'}]
        rows = [dict(sample='split', protein_id=str(i), model=m.model_id, gene=m.gene) for i,m in enumerate(models)]
        rows += [dict(sample='fused', protein_id='one', model=m.model_id, gene=m.gene) for m in models]
        amr.annotate_rows(rows, models)
        self.assertTrue(all(r['architecture_evidence']=='single_component_only' for r in rows[:2]))
        self.assertTrue(all(r['architecture_evidence']=='AAC_and_APH_on_same_protein' for r in rows[2:]))
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            amr.write_reports(out, models, [dict(sample=s,protein_count=2,status='searched')
                                           for s in ['split','fused']], rows, engine.table)
            fusion = {r['sample']:r for r in read(out/'amr_marker_summary.csv') if r['target'].startswith('aac(')}
            self.assertEqual(fusion['split']['status'], 'partial_components_detected')
            self.assertEqual(fusion['fused']['status'], 'paired_components_detected')
            counts = {r['sample']:r for r in read(out/'amr_category_summary.csv') if r['drug_class']=='aminoglycoside'}
            self.assertEqual(counts['split']['amr_family_proteins'], '2')
            self.assertEqual(counts['fused']['amr_family_proteins'], '1')


@unittest.skipUnless(shutil.which('hmmsearch'), 'Real HMMER required')
class ReferenceTests(unittest.TestCase):
    def test_public_reference_proteins_and_native_targets(self):
        controls = json.loads((ROOT/'tests/fixtures/amr_reference_controls.json').read_text())['controls']
        proteins = {p.identifier:p.sequence for p in io.protein_fasta(ROOT/'tests/fixtures/amr_reference_controls.faa')}
        for control in controls:
            self.assertEqual(hashlib.sha256(proteins[control['protein_id']].encode()).hexdigest(),
                             control['sequence_sha256'])
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inputs=root/'inputs';inputs.mkdir()
            shutil.copyfile(ROOT/'tests/fixtures/amr_reference_controls.faa',inputs/'references.faa')
            (inputs/'zero.faa').write_text('>zero\n'+'A'*150+'\n')
            command=[sys.executable,str(ROOT/'MagicLamp.py'),'AMRGenie','-bin_dir',str(inputs),
                     '-bin_ext','faa','--orfs','--norm','-out',str(root/'out')]
            result=subprocess.run(command,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            rows=read(root/'out/summary.csv')
            for control in controls:
                own=[r for r in rows if r['protein_id']==control['protein_id']]
                if control['expected_model']:
                    self.assertTrue(any(r['model']==control['expected_model'] for r in own),control['gene'])
                if control.get('native') or control['expected_model'] is None:
                    self.assertFalse(any(r['evidence_type']=='amr_family' for r in own),control['gene'])
            family=read(root/'out/amr_family_hits.csv')
            self.assertTrue(family)
            self.assertTrue(all(r['evidence_type']=='amr_family' for r in family))
            fusion_id=next(c['protein_id'] for c in controls if c['gene']=="aac(6')-Ie")
            fusion=[r for r in family if r['protein_id']==fusion_id]
            self.assertTrue(fusion)
            self.assertTrue(all(r['amr_evidence']=='fusion_architecture_supported' for r in fusion))
            markers=read(root/'out/amr_marker_summary.csv')
            self.assertEqual(len(markers),82)
            self.assertTrue(all(r['status']=='not_assessed_nucleotide' for r in markers if r['target']=='23S rRNA'))
            for r in markers:
                if r['target'] in {'erm(T)','poxtA','dfrA/dfrS1','dfrB (native S. aureus)'}:
                    self.assertEqual(r['specific_family_proteins'],'0')
            zero=[r for r in read(root/'out/amr_category_summary.csv') if r['sample']=='zero.faa']
            self.assertTrue(zero)
            self.assertTrue(all(r['amr_family_proteins']=='0' and r['broad_domain_proteins']=='0' for r in zero))
            beta=next(r for r in read(root/'out/amr_category_summary.csv')
                      if r['sample']=='references.faa' and r['drug_class']=='beta_lactam')
            self.assertEqual(beta['amr_family_proteins'],'3')
            run=json.loads((root/'out/run.json').read_text())
            self.assertFalse(run['amr_panel']['phenotype_predicted'])
            self.assertFalse(run['amr_panel']['variants_assessed'])

    def test_omni_category_filter_marks_unsearched_targets(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inputs=root/'inputs';inputs.mkdir()
            (inputs/'zero.faa').write_text('>zero\n'+'A'*150+'\n')
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'OmniGenie','-genie','amr',
                '-bin_dir',str(inputs),'-bin_ext','faa','--orfs','-cat','macrolide',
                '-out',str(root/'out')],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            rows={r['target']:r for r in read(root/'out/amr_marker_summary.csv')}
            self.assertEqual(rows['mecA']['status'],'not_searched_category_filter')
            self.assertEqual(rows['erm(A)']['status'],'no_family_hit')
            self.assertEqual(rows['23S rRNA']['status'],'not_assessed_nucleotide')


if __name__=='__main__':
    unittest.main()
