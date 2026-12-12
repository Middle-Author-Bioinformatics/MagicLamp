"""Readable cluster grouping, conservative decisions, and search-free backfill."""
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from latest import amr_review


def row(sample='s', contig='c', cluster='C000001', protein='p', order=1,
        evidence='broad_family_only', kind='broad_domain', **extra):
    return dict(sample=sample,contig=contig,cluster_id=cluster,protein_id=protein,
                gene_order=order,start=order*100,end=order*100+99,strand=1,gene='family',
                model='PFtest',amr_evidence=evidence,evidence_type=kind,**extra)


def read(path):
    with path.open() as handle:return list(csv.DictReader(handle))


class ReviewTests(unittest.TestCase):
    def test_separators_group_by_sample_and_contig_and_sort_genomic_order(self):
        rows=[row(protein='late',order=10),row(protein='early',order=1),
              row(sample='second',protein='other_sample'),row(contig='other',protein='other_contig')]
        amr_review.annotate(rows)
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            stats=amr_review.write_reports(out,rows)
            self.assertEqual(stats['review_groups'],3)
            text=(out/'amr_clusters.txt').read_text()
            self.assertEqual(text.splitlines().count('####'),3)
            self.assertLess(text.index('  early |'),text.index('  late |'))
            visual=read(out/'amr_clusters.csv')
            self.assertEqual(sum(r['sample']=='####' for r in visual),3)
            machine=read(out/'amr_hit_assessment.csv')
            self.assertEqual(len(machine),4)
            self.assertFalse(any(r['sample']=='####' for r in machine))
            self.assertIn('NO PRIORITIZED AMR DETERMINANT CANDIDATE IN THIS GROUP.',text)

    def test_nonspecific_evidence_and_missing_context_are_not_false_gene_claims(self):
        rows=[row(evidence='context_supported_candidate'), # broad domain cannot be promoted
              row(kind='regulatory_context',evidence='regulatory_context_only'),
              row(evidence='variant_analysis_required'),
              row(kind='amr_family',evidence='system_component_requires_review',missing_context_genes='vanA;vanX'),
              row(kind='amr_family',evidence='system_component_requires_review',context_status='not_assessed'),
              row(kind='amr_family',evidence='component_requires_review'),
              row(kind='amr_family',evidence='amr_family_candidate'),
              row(kind='amr_family',evidence='context_supported_candidate')]
        amr_review.annotate(rows)
        self.assertEqual([r['exclude_from_determinant_calls'] for r in rows],
                         ['yes','yes','yes','review','not_assessed','review','no','no'])
        self.assertEqual(rows[0]['amr_assessment'],'NOT_AMR_EVIDENCE')
        self.assertEqual(rows[3]['amr_assessment'],'INCOMPLETE_OR_UNSUPPORTED_SYSTEM')
        self.assertIn('vanA;vanX',rows[3]['assessment_reason'])
        self.assertIn('independent resistance activity',rows[5]['assessment_reason'])
        self.assertEqual(amr_review.classify({})['amr_assessment'],'ASSESSMENT_UNAVAILABLE')

    def test_unclustered_proteins_are_not_fabricated_genomic_clusters(self):
        rows=[row(cluster='',protein='a'),row(cluster='',protein='b'),row(cluster='',protein='a',order=2)]
        amr_review.annotate(rows)
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory);amr_review.write_reports(out,rows)
            text=(out/'amr_clusters.txt').read_text()
            self.assertEqual(text.splitlines().count('####'),2)
            self.assertIn('UNCLUSTERED PROTEIN: a',text)
            self.assertNotIn('\nCLUSTER:',text)

    def test_gzip_report_only_cli_uses_no_tools_and_preserves_source(self):
        with tempfile.TemporaryDirectory(prefix='AMR review ') as directory:
            root=Path(directory);source=root/'results';source.mkdir();out=root/'review'
            rows=[row(kind='amr_family',evidence='amr_family_candidate')]
            rows[0]['sequence']='A'*200000 # Exceeds csv's normal field size; not retained.
            summary=source/'amrgenie-summary.csv.gz'
            with gzip.open(summary,'wt',newline='') as handle:
                writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
            manifest=source/'run.json'
            manifest.write_text(json.dumps(dict(status='complete',suite_version='4.2.0',
                effective_library='AMRGenie',samples=[{'sample':'s'},{'sample':'zero'}],parameters={'d':10})))
            before={p.name:p.read_bytes() for p in [summary,manifest]}
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'AMRGenie','--report-only',str(source),
                '-out',str(out)],env=dict(os.environ,PATH='/no-search-tools'),capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertIn('no HMM searches rerun',result.stdout)
            for p in [summary,manifest]:self.assertEqual(p.read_bytes(),before[p.name])
            assessed=read(out/'amr_hit_assessment.csv')
            self.assertEqual(assessed[0]['amr_assessment'],'AMR_FAMILY_CANDIDATE')
            self.assertNotIn('sequence',assessed[0])
            self.assertIn('Samples with no passing HMM hits: zero',(out/'amr_clusters.txt').read_text())
            provenance=json.loads((out/'amr_review-run.json').read_text())
            self.assertFalse(provenance['hmm_searches_rerun'])
            self.assertEqual(provenance['source_parameters']['d'],10)
            self.assertEqual(provenance['source_suite_version'],'4.2.0')

    def test_old_summary_and_nonempty_output_are_refused(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'summary.csv';out=root/'out'
            source.write_text('sample,protein_id,model\ns,p,m\n')
            with self.assertRaisesRegex(ValueError,'4.2'):
                amr_review.regenerate(source,out)
            self.assertFalse(out.exists())
            out.mkdir();(out/'keep').write_text('do not overwrite')
            with self.assertRaisesRegex(ValueError,'new or empty'):
                amr_review.regenerate(source,out)
            self.assertEqual((out/'keep').read_text(),'do not overwrite')

    def test_failed_source_manifest_is_refused(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            (root/'summary.csv').write_text('sample,protein_id,model,amr_evidence,evidence_type\n')
            (root/'run.json').write_text(json.dumps(dict(status='failed',genie='AMRGenie')))
            with self.assertRaisesRegex(ValueError,'did not complete'):
                amr_review.regenerate(root)
            self.assertFalse((root/'amr_review').exists())

    def test_zero_hit_results_still_explain_assessment(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);amr_review.write_reports(root,[],['zero'])
            self.assertEqual(read(root/'amr_hit_assessment.csv'),[])
            text=(root/'amr_clusters.txt').read_text()
            self.assertIn('Hit rows: 0',text)
            self.assertIn('zero',text)
            self.assertNotIn('\n####\n',text)


if __name__=='__main__':
    unittest.main()
