"""Positive and counterexample AMR neighborhoods; proximity is never a phenotype call."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from latest import amr_context, context, engine, io
from latest.models import load_models


class ContextTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.models, _ = load_models('AMRGenie')
        cls.by = {m.model_id: m for m in cls.models}

    def locus(self, ids, orders=None, starts=None, strands=None, contigs=None):
        n = len(ids)
        orders = orders or list(range(1, n+1))
        starts = starts or [50000 + i*1200 for i in range(n)]
        strands = strands or [1]*n
        contigs = contigs or ['contig']*n
        proteins = {str(i): io.Protein('gene'+str(i), 'A'*150, contigs[i], starts[i],
            starts[i]+449, strands[i], orders[i], 100000) for i in range(n)}
        hits = [dict(target=str(i), model=self.by[m]) for i,m in enumerate(ids)]
        return hits, proteins

    def assess(self, hits, proteins, enabled=True, gap=10, span=20000, domains=None):
        amr_context.assess(hits, domains or [], proteins, enabled, gap, span, self.models)
        return hits

    def test_vanhax_both_strands_and_regulatory_family_context(self):
        for strand in [1, -1]:
            ids=['NF000492.1','NF012217.1','NF033115.1','NF000401.1','NF033091.0']
            orders=[3,4,5,1,2] if strand==1 else [3,2,1,5,4]
            hits, proteins=self.locus(ids, orders, starts=[50000+o*1200 for o in orders], strands=[strand]*5)
            self.assess(hits, proteins)
            for h in hits[:3]:
                self.assertEqual(h['context_status'],'supported_vanHAX_core')
                self.assertEqual(h['amr_evidence'],'context_supported_candidate')
                self.assertEqual(h['complex_completeness'],'3/3 core')
                self.assertEqual(h['context_regulators'],'vanR_A;vanS_family')
            self.assertTrue(all(h['amr_evidence']=='regulatory_context_only' for h in hits[3:]))

    def test_no_support_for_missing_distant_cross_contig_or_inconsistent_components(self):
        ids=['NF000492.1','NF012217.1','NF033115.1']
        cases=[dict(contigs=['c','c','other']),dict(orders=[1,2,20]),
               dict(starts=[50000,51000,90000]),dict(strands=[1,-1,1]),
               dict(orders=[1,3,2])]
        for kwargs in cases:
            with self.subTest(kwargs=kwargs):
                hits, proteins=self.locus(ids, **kwargs)
                self.assess(hits, proteins)
                self.assertTrue(all(h['amr_evidence']=='system_component_requires_review' for h in hits))
        hits, proteins=self.locus(['NF000492.1'])
        self.assess(hits, proteins)
        self.assertEqual(hits[0]['missing_context_genes'],'vanA;vanX')
        self.assertEqual(hits[0]['false_positive_risk'],'system_not_established')

    def test_no_transitive_neighborhoods_and_user_distance_limits(self):
        hits, proteins=self.locus(['NF000492.1','NF012217.1','NF033115.1'], orders=[1,12,23])
        groups=context.assign_clusters(hits, proteins, True, 10, max_span_bp=20000, bounded=True)
        self.assertEqual(len(groups),2)
        self.assess(hits, proteins)
        self.assertFalse(any(h['amr_evidence'] in amr_context.SUPPORTED for h in hits))
        hits, proteins=self.locus(['NF000492.1','NF012217.1','NF033115.1'], orders=[1,3,5])
        self.assess(hits, proteins, gap=1)
        self.assertFalse(any(h['amr_evidence'] in amr_context.SUPPORTED for h in hits))
        self.assess(hits, proteins, gap=3)
        self.assertTrue(all(h['amr_evidence'] in amr_context.SUPPORTED for h in hits))

    def test_same_protein_cannot_supply_multiple_core_genes(self):
        hits, proteins=self.locus(['NF000492.1','NF012217.1','NF033115.1'])
        for h in hits:h['target']='0'
        self.assess(hits, proteins)
        self.assertFalse(any(h['amr_evidence'] in amr_context.SUPPORTED for h in hits))

    def test_nonspecific_domains_cannot_complete_or_become_amr_genes(self):
        hits, proteins=self.locus(['NF000492.1','PF07478','NF033115.1','PF00072'])
        self.assess(hits, proteins)
        self.assertFalse(any(h['amr_evidence'] in amr_context.SUPPORTED for h in hits))
        self.assertEqual(hits[1]['amr_evidence'],'broad_family_only')
        self.assertEqual(hits[3]['amr_evidence'],'variant_analysis_required')
        self.assertEqual(hits[1]['false_positive_risk'],'nonspecific_for_AMR')

    def test_missing_mec_and_bla_regulators_never_invalidate_determinants(self):
        for gene in ['NF000409.1','NF000407.1','NF033139.1']:
            hits, proteins=self.locus([gene])
            self.assess(hits, proteins)
            self.assertEqual(hits[0]['amr_evidence'],'amr_family_candidate')
            self.assertEqual(hits[0]['context_requirement'],'optional_regulatory_support')
            self.assertIn('retained',hits[0]['context_annotation'])

    def test_optional_regulators_must_be_distinct_local_proteins(self):
        hits, proteins=self.locus(['NF033139.1','NF000186.1','NF033108.1'], strands=[-1,1,1])
        self.assess(hits, proteins)
        self.assertEqual(hits[0]['context_status'],'regulatory_neighborhood_supported')
        hits[2]['target']='1'
        self.assess(hits, proteins)
        self.assertEqual(hits[0]['amr_evidence'],'amr_family_candidate')

    def test_disabled_clustering_and_contig_boundary_flags(self):
        hits, proteins=self.locus(['NF000492.1','NF012217.1','NF033115.1'])
        self.assess(hits, proteins, enabled=False)
        self.assertTrue(all(h['context_status']=='not_assessed' for h in hits))
        for circular in [False,True]:
            proteins['0'].start, proteins['0'].end=1,450
            proteins['0'].contig_circular=circular
            self.assess(hits, proteins)
            self.assertEqual(hits[0]['contig_boundary'], 'near_circular_origin' if circular else 'near_linear_contig_end')
        proteins['0'].contig_length=''
        self.assess(hits, proteins)
        self.assertEqual(hits[0]['contig_boundary'],'unknown_contig_length')

    def test_fusion_requires_ordered_alignments_on_same_protein(self):
        hits, proteins=self.locus(['NF000507.1','NF000508.1'])
        hits[1]['target']='0'
        domains=[dict(target='0', model=self.by['NF000507.1'], ali_from=1, ali_to=190),
                 dict(target='0', model=self.by['NF000508.1'], ali_from=175, ali_to=480)]
        self.assess(hits, proteins, enabled=False, domains=domains)
        self.assertTrue(all(h['amr_evidence']=='fusion_architecture_supported' for h in hits))
        domains[1].update(ali_from=20,ali_to=480)
        self.assess(hits, proteins, domains=domains)
        self.assertTrue(all(h['amr_evidence']=='component_requires_review' for h in hits))
        domains[1].update(ali_from=1,ali_to=100)
        self.assess(hits, proteins, domains=domains)
        self.assertTrue(all(h['amr_evidence']=='component_requires_review' for h in hits))
        hits[1]['target']='1';domains[1]['target']='1'
        self.assess(hits, proteins, domains=domains)
        self.assertTrue(all(h['amr_evidence']=='component_requires_review' for h in hits))

    def test_amr_default_gap_and_omni_alias(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/'zero.faa').write_text('>zero\nAAAA\n')
            for name,extra in [('AMRGenie',[]),('OmniGenie',['-genie','amr'])]:
                args=engine.make_parser(name).parse_args(['-bin_dir',str(root),'-bin_ext','faa',*extra])
                # Full parser defaults are resolved by the effective library at run time.
                self.assertIsNone(args.d)
                self.assertEqual(args.amr_max_span_bp,20000)


@unittest.skipUnless(shutil.which('hmmsearch'), 'Real HMMER required')
class RealContextTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which('prodigal'), 'Prodigal required')
    def test_nucleotide_coordinates_and_explicit_distance_parameters(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inputs=root/'input';inputs.mkdir()
            shutil.copyfile(ROOT/'latest/fixtures/B_subtilis_first_30kb.fna',inputs/'fixture.fna')
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'AMRGenie','-bin_dir',str(inputs),
                '-bin_ext','fna','--meta','--no-progress','-d','2','--amr-max-span-bp','5000',
                '-out',str(root/'out')],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            manifest=json.loads((root/'out/run.json').read_text())
            self.assertEqual(manifest['max_intervening_cds'],2)
            self.assertEqual(manifest['amr_panel']['max_neighborhood_span_bp'],5000)
            with (root/'out/summary.csv').open() as f:rows=list(csv.DictReader(f))
            self.assertTrue(rows)
            self.assertTrue(all(r['contig_length']=='30000' for r in rows))

    @unittest.skipUnless(shutil.which('hmmemit'), 'Full HMMER required')
    def test_added_regulators_are_detected_but_not_counted_as_determinants(self):
        models,_=load_models('AMRGenie')
        regulators=[m for m in models if m.properties['evidence_type']=='regulatory_context']
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inputs=root/'input';inputs.mkdir()
            with (inputs/'regulators.faa').open('w') as out:
                for m in regulators:
                    emitted=subprocess.run(['hmmemit','-c',str(m.path)],capture_output=True,text=True,check=True)
                    out.write('>'+m.model_id+'\n'+''.join(x for x in emitted.stdout.splitlines() if not x.startswith('>'))+'\n')
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'AMRGenie','-bin_dir',str(inputs),
                '-bin_ext','faa','--orfs','--no-progress','-out',str(root/'out')],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            with (root/'out/summary.csv').open() as f:rows=list(csv.DictReader(f))
            for m in regulators:self.assertTrue(any(r['protein_id']==m.model_id and r['model']==m.model_id for r in rows))
            self.assertTrue(all(r['amr_evidence']=='regulatory_context_only' for r in rows if r['evidence_type']=='regulatory_context'))
            with (root/'out/amr_family_hits.csv').open() as f:self.assertEqual(list(csv.DictReader(f)),[])
            with (root/'out/amr_category_summary.csv').open() as f:
                self.assertTrue(all(r['amr_family_proteins']=='0' for r in csv.DictReader(f)))

    def test_genbank_context_and_protein_only_run_with_same_reference_sequences(self):
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from Bio.SeqFeature import SeqFeature, FeatureLocation
        metadata=json.loads((ROOT/'tests/fixtures/amr_reference_controls.json').read_text())['controls']
        seqs={p.identifier:p.sequence for p in io.protein_fasta(ROOT/'tests/fixtures/amr_reference_controls.faa')}
        genes=['vanH','vanA','vanX-A']
        chosen={g:seqs[next(r['protein_id'] for r in metadata if r['gene']==g)] for g in genes}
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inputs=root/'input';inputs.mkdir()
            for name,strands,offsets in [('good',[1,1,1],[50000,52000,54000]),
                                         ('conflict',[1,-1,1],[50000,52000,54000])]:
                record=SeqRecord(Seq('N'*100000),id=name,description='reference context control')
                record.annotations['molecule_type']='DNA'
                for g,strand,start in zip(genes,strands,offsets):
                    record.features.append(SeqFeature(FeatureLocation(start,start+len(chosen[g])*3,strand=strand),
                        type='CDS',qualifiers={'locus_tag':[g],'translation':[chosen[g]]}))
                SeqIO.write(record,str(inputs/(name+'.gbk')),'genbank')
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'AMRGenie','-bin_dir',str(inputs),
                '-bin_ext','gbk','--gbk','--no-progress','-out',str(root/'out')],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            with (root/'out/amr_context_supported.csv').open() as f:rows=list(csv.DictReader(f))
            self.assertEqual({r['sample'] for r in rows},{'good.gbk'})
            self.assertEqual({r['gene'] for r in rows},{'vanH','vanA','vanX'})
            with (root/'out/amr_hit_assessment.csv').open() as f:assessment=list(csv.DictReader(f))
            core=[r for r in assessment if r['evidence_type']=='amr_family']
            self.assertTrue(all(r['amr_assessment']=='CONTEXT_SUPPORTED_CANDIDATE' for r in core if r['sample']=='good.gbk'))
            self.assertTrue(all(r['amr_assessment']=='SYSTEM_ARRANGEMENT_CONFLICT' for r in core if r['sample']=='conflict.gbk'))
            self.assertIn('\n####\n',(root/'out/amr_clusters.txt').read_text())
            self.assertEqual(json.loads((root/'out/run.json').read_text())['max_intervening_cds'],10)
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'OmniGenie','-genie','amr',
                '-bin_dir',str(inputs),'-bin_ext','gbk','--gbk','--no-progress','-out',str(root/'omni')],
                capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(json.loads((root/'omni/run.json').read_text())['max_intervening_cds'],10)
            fasta=root/'faa';fasta.mkdir()
            (fasta/'same.faa').write_text(''.join('>'+g+'\n'+s+'\n' for g,s in chosen.items()))
            result=subprocess.run([sys.executable,str(ROOT/'MagicLamp.py'),'AMRGenie','-bin_dir',str(fasta),
                '-bin_ext','faa','--orfs','--no-progress','-out',str(root/'orfs')],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            with (root/'orfs/amr_context_supported.csv').open() as f:self.assertEqual(list(csv.DictReader(f)),[])
            with (root/'orfs/amr_neighborhoods.csv').open() as f:self.assertEqual(list(csv.DictReader(f)),[])


if __name__=='__main__':
    unittest.main()
