"""Independent full-RefSeq inventory and thirteen controlled artifact audits.

QUAST and BUSCO files below are constructed QC artifacts; no biological QC run
or population error-rate estimate is claimed. GFF grouping is independent of
AssemblyTrace. Translation shares Biopython, not experimental protein truth.
"""
from __future__ import annotations
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import tempfile
from urllib.parse import unquote
from Bio import SeqIO
from Bio.Seq import Seq
from assemblytrace.annotation import audit_annotation
from assemblytrace.provenance import capture_manifest
from assemblytrace.release import audit_release
try:
    from .validate_refseq_full_v060 import fetch
except ImportError:
    from validate_refseq_full_v060 import fetch

ROOT = Path(__file__).resolve().parent
ANNOTATION_CASES = ('baseline', 'gene_cds_id_collision', 'out_of_bounds', 'missing_parent', 'partial_flag', 'partial_range', 'protein_mismatch')
RELEASE_CASES = ('consistent_snapshot', 'missing_manifest', 'stale_quast', 'same_length_modified_genome', 'missing_faa', 'partial_without_binding')


try:
    from .refseq_oracle import independent_inventory
except ImportError:
    from refseq_oracle import independent_inventory


def run(cache, out):
    cache = Path(cache); out = Path(out); out.mkdir(parents=True, exist_ok=True)
    files = fetch(cache)  # Checks every full compressed input against pinned SHA256.
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        for short, local in [('genomic.fna.gz','genome.fa'),('genomic.gff.gz','genes.gff3'),('protein.faa.gz','proteins.faa')]:
            (d/local).write_bytes(gzip.decompress(files[short].read_bytes()))
        fa=d/'genome.fa'; gff=d/'genes.gff3'; faa=d/'proteins.faa'
        original=gff.read_text(); originalfa=fa.read_text(); originalaa=faa.read_text()
        refs={r.id:str(r.seq) for r in SeqIO.parse(fa,'fasta')}
        inventory=independent_inventory(fa,gff,faa)
        (out/'refseq_independent_inventory.json').write_text(json.dumps(inventory,indent=2)+'\n')
        assert inventory['groups']==4318, inventory['groups']
        assert inventory['protein_states']=={'PASS':4294,'NOT_EVALUABLE':24}, inventory['protein_states']
        assert inventory['exclusion_reasons']=={'missing_protein_id':18,'translation_exception_or_pseudogene':6}, inventory['exclusion_reasons']
        selected=next(x for x in inventory['per_protein'] if x['state']=='PASS')
        pid=selected['protein_id']
        cdsline=next(l for l in original.splitlines() if '\tCDS\t' in l and ('protein_id='+pid) in l.split('\t')[8].split(';'))
        p=cdsline.split('\t'); parent=next(x.split('=',1)[1] for x in p[8].split(';') if x.startswith('Parent='))
        baseline_ne=sum(inventory['exclusion_reasons'].values())
        partial_delta=int(selected['state']=='PASS')
        cases=[]
        def check(name,replacement=None,aa=None,expected_code=None,expected_ne=None):
            gff.write_text(original.replace(cdsline,replacement) if replacement else original)
            faa.write_text(aa if aa is not None else originalaa)
            r=audit_annotation(fa,gff,faa=faa); codes={x['code'] for x in r['issues']}
            ok=(expected_code in codes if expected_code else r['errors']==0)
            if expected_ne is not None: ok &= r['proteins']['not_evaluable']==expected_ne
            cases.append({'case':name,'expected_code':expected_code,'expected_not_evaluable':expected_ne,'expectation_met':bool(ok),'result':r})
        check('baseline',expected_ne=baseline_ne)
        baseline=cases[0]['result']
        assert baseline['proteins']['matched']==4294 and baseline['proteins']['mismatched']==0
        assert {k:v for k,v in baseline['proteins']['not_evaluable_reasons'].items() if v}==inventory['exclusion_reasons']
        q=p.copy(); q[8]=';'.join('ID='+parent if x.startswith('ID=') else x for x in q[8].split(';')); check('gene_cds_id_collision','\t'.join(q),expected_code='DUPLICATE_FEATURE_ID')
        q=p.copy(); q[4]=str(len(refs[q[0]])+1); check('out_of_bounds','\t'.join(q),expected_code='INVALID_COORDINATES')
        q=p.copy(); q[8]=q[8].replace('Parent='+parent,'Parent=nonexistent'); check('missing_parent','\t'.join(q),expected_code='MISSING_PARENT')
        q=p.copy(); q[8]+=';partial=true'; check('partial_flag','\t'.join(q),expected_ne=baseline_ne+partial_delta)
        q=p.copy(); q[8]+=';start_range=.,'+q[3]; check('partial_range','\t'.join(q),expected_ne=baseline_ne+partial_delta)
        aalines=originalaa.splitlines(); idx=next(i for i,l in enumerate(aalines) if l.split()[0]=='>'+pid)
        aalines[idx+1]=('A' if aalines[idx+1][0]!='A' else 'G')+aalines[idx+1][1:]
        check('protein_mismatch',aa='\n'.join(aalines)+'\n',expected_code='PROTEIN_SEQUENCE_MISMATCH')
        gff.write_text(original); faa.write_text(originalaa)
        (out/'refseq_corruption_controls.json').write_text(json.dumps({'selected_partial_model':selected,'partial_not_evaluable_delta':partial_delta,'cases':cases},indent=2)+'\n')
        quast=d/'quast_report.tsv'; total=sum(map(len,refs.values()))
        quast.write_text(f'# contigs (>= 0 bp)\t{len(refs)}\nTotal length (>= 0 bp)\t{total}\n')
        busco=d/'busco.txt'; busco.write_text('C:99.0%[S:99.0%,D:0.0%],F:0.0%,M:1.0%,n:100\n')
        manifest=d/'manifest.json'; capture_manifest(fa,[gff,faa,quast,busco],manifest)
        release=[]
        def rel(name,expected,code=None,**kw):
            r=audit_release(fa,gff=gff,faa=faa,quast=quast,busco=busco,**kw)
            ok=r['status']==expected and (code is None or code in {x['code'] for x in r['issues']})
            release.append({'case':name,'expected_status':expected,'expected_code':code,'expectation_met':ok,'result':r})
        rel('consistent_snapshot','review',manifest=manifest)
        rel('missing_manifest','review')
        quast.write_text(f'# contigs (>= 0 bp)\t1\nTotal length (>= 0 bp)\t{total-1}\n'); rel('stale_quast','fail','QUAST_METRICS_CONFLICT',manifest=manifest)
        quast.write_text(f'# contigs (>= 0 bp)\t1\nTotal length (>= 0 bp)\t{total}\n')
        fa.write_text(originalfa.replace('\nA','\nC',1)); assert fa.read_text()!=originalfa
        rel('same_length_modified_genome','fail','PROVENANCE_ASSEMBLY_CONFLICT',manifest=manifest); fa.write_text(originalfa)
        faa.rename(d/'hidden.faa'); rel('missing_faa','fail','REQUESTED_FILE_MISSING',manifest=manifest); (d/'hidden.faa').rename(faa)
        gff.write_text(original.replace(cdsline,cdsline+';partial=true')); rel('partial_without_binding','review','PROTEIN_CONCORDANCE_PARTIAL')
        assert tuple(c['case'] for c in cases)==ANNOTATION_CASES
        assert tuple(c['case'] for c in release)==RELEASE_CASES
        summary={'cases':release,'false_authenticated_provenance':sum(x['result']['provenance'].get('relationship')=='verified_input_binding' for x in release),
                 'expectations_met':sum(x['expectation_met'] for x in release),'n_cases':len(RELEASE_CASES),
                 'annotation_controls':len(ANNOTATION_CASES),'selected_partial_model':selected,'partial_not_evaluable_delta':partial_delta,
                 'scope':'Controlled artifacts on one genome; synthetic QUAST/BUSCO metrics; no population error-rate inference.'}
        (out/'artifact_audit.json').write_text(json.dumps(summary,indent=2)+'\n')
        (out/'full_ecoli_annotation.json').write_text(json.dumps({'tool':baseline,'independent':inventory['protein_states'],'exclusion_reasons':inventory['exclusion_reasons'],'groups':inventory['groups']},indent=2)+'\n')
        assert all(c['expectation_met'] for c in cases), [c['case'] for c in cases if not c['expectation_met']]
        assert all(c['expectation_met'] for c in release), [c['case'] for c in release if not c['expectation_met']]
        return {'refseq_states':inventory['protein_states'],'annotation_controls':len(ANNOTATION_CASES),'release_controls':len(RELEASE_CASES),'all_expected':True}


def main():
    p=argparse.ArgumentParser(); p.add_argument('--cache',type=Path,default=ROOT/'cache/refseq'); p.add_argument('--out',type=Path,default=ROOT/'recovery_20261014')
    args=p.parse_args(); print(json.dumps(run(args.cache,args.out),indent=2))

if __name__=='__main__': main()
