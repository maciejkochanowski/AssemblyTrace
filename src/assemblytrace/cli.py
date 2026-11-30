"""CLI for AssemblyTrace. The v0.1 positional comparison remains valid."""
import argparse
import json
from pathlib import Path
import sys
from .core import compare
from .identity import identity_mapping
from .provenance import capture_manifest,capture_run,resolve_manifest
from .release import audit_release,write_reports,discover_project,collect_release_inputs
from .annotation import audit_annotation
from .change import compare_changes,parse_cs_paf,annotate_change_impact
from .indels import normalize_variants
from .io_safety import validate_output_paths,atomic_write_text
from .variant_input import load_variants


def _json(data,path=None):
    content=json.dumps(data,indent=2,ensure_ascii=False)+'\n'
    if path:
        atomic_write_text(Path(path),content)
    else:print(content,end='')


def _report_paths(out_dir):
    return [Path(out_dir)/name for name in ('audit.json','issues.tsv','report.html')]


def _preflight(args,found=None):
    """Protect explicit and indirectly consumed files before computing a result."""
    inputs=[]
    for name in ('a','b','assembly','manifest','gff','faa','cds','quast','busco',
                 'checksums','before','after','paf','variants_json','reference'):
        value=getattr(args,name,None)
        if value:inputs.append(Path(value))
    inputs.extend(Path(value) for value in getattr(args,'artifact',[]))
    inputs.extend(Path(value) for value in getattr(args,'expect',[]))
    inputs.extend(Path(value) for value in (found or {}).values() if value)
    outputs=([Path(args.output)] if getattr(args,'output',None) else [])
    if getattr(args,'out_dir',None):outputs.extend(_report_paths(args.out_dir))
    validate_output_paths(inputs,outputs)
    if args.command in ('resolve','release-check','audit'):
        indirect=collect_release_inputs(manifest=getattr(args,'manifest',None),
                                        checksums=getattr(args,'checksums',None) or (found or {}).get('checksums'))
        validate_output_paths(inputs+indirect,outputs)


def _with_annotation(result,gff):
    annotation=annotate_change_impact(result['variants'],gff)
    return {**result,'variants':annotation['variants'],
            'annotation_limitations':annotation['limitations']}


def _pair_from_files(a,b,*,k=31,with_kmers=True,ids=('a','b')):
    from .scan import describe
    from .versions import diff_versions
    va=describe(Path(a),'assembly');vb=describe(Path(b),'assembly')
    va.update(id=ids[0],representative=str(a));vb.update(id=ids[1],representative=str(b))
    return diff_versions(va,vb,k=k,with_kmers=with_kmers),va,vb


def _requested_outputs(argv):
    """Recover destinations for failure diagnostics, including --option=value."""
    outputs=[]
    for i,arg in enumerate(argv):
        option,sep,value=arg.partition('=')
        if option not in ('--output','--out-dir'):continue
        if not sep:
            if i+1>=len(argv):continue
            value=argv[i+1]
        outputs.extend(_report_paths(value) if option=='--out-dir' else [Path(value)])
    return outputs


def _parser():
    p=argparse.ArgumentParser(description='Assembly identity, provenance and release consistency auditing')
    sub=p.add_subparsers(dest='command',required=True)
    q=sub.add_parser('scan',help='Scan a project directory: versions, differences, attribution, PROV, RO-Crate, lockfile')
    q.add_argument('project');q.add_argument('--out-dir',required=True)
    q.add_argument('--k',type=int,default=31,help='k-mer size of the discriminating panels (default 31)')
    q.add_argument('--threads',type=int,default=4)
    q.add_argument('--full-hash',action='store_true',help='SHA-256 every file, including alignments above 512 MB')
    q.add_argument('--name',help='dataset name for the RO-Crate');q.add_argument('--quiet',action='store_true')
    q.add_argument('--fail-on-review',action='store_true',help='return 3 when the verdict is review')
    q.add_argument('--latest',help='the release: an assembly FASTA of the project (or a version id) that the other files are checked against')
    q.add_argument('--license',help='licence of the project data for the RO-Crate (a URL such as https://spdx.org/licenses/CC-BY-4.0); none is asserted otherwise')
    q=sub.add_parser('verify',help='Recompute every file pinned in a lockfile and report drift')
    q.add_argument('project');q.add_argument('--lock',help='lockfile (default: <project>/assemblytrace.lock.json or scan output)')
    q.add_argument('--output')
    q=sub.add_parser('diff',help='Alignment-free events between two near-identical assemblies')
    q.add_argument('a');q.add_argument('b');q.add_argument('--output');q.add_argument('--k',type=int,default=31)
    q.add_argument('--no-kmers',action='store_true',help='omit the discriminating k-mer panel')
    q=sub.add_parser('lift',help='Move GFF3/GTF, BED or VCF coordinates exactly from one version to another')
    q.add_argument('input');q.add_argument('--from',dest='src',required=True);q.add_argument('--to',dest='dst',required=True)
    q.add_argument('--output',required=True);q.add_argument('--unmapped',help='file for records that cannot be placed')
    q=sub.add_parser('seqcol',help='GA4GH refget seqcol digests of a FASTA')
    q.add_argument('a');q.add_argument('--output');q.add_argument('--level',type=int,choices=(0,1,2),default=1)
    q=sub.add_parser('identity',help='Compare FASTA identities and map contigs')
    q.add_argument('a');q.add_argument('b');q.add_argument('--output')
    q=sub.add_parser('snapshot',help='Record current hashes; NOT execution proof')
    q.add_argument('--assembly',required=True);q.add_argument('--artifact',action='append',default=[]);q.add_argument('--output',required=True)
    q=sub.add_parser('capture-run',help='Execute external QC command and record input/output hashes')
    q.add_argument('--assembly',required=True);q.add_argument('--artifact',action='append',default=[]);q.add_argument('--output',required=True)
    q.add_argument('argv',nargs=argparse.REMAINDER)
    q=sub.add_parser('resolve',help='Verify file hashes against a manifest')
    q.add_argument('manifest');q.add_argument('--assembly');q.add_argument('--output')
    q=sub.add_parser('release-check',aliases=['audit'],help='Audit assembly and related outputs')
    q.add_argument('--assembly');q.add_argument('--project-dir');q.add_argument('--gff');q.add_argument('--faa');q.add_argument('--cds')
    q.add_argument('--quast');q.add_argument('--busco');q.add_argument('--manifest');q.add_argument('--checksums');q.add_argument('--expect',action='append',default=[])
    q.add_argument('--out-dir',required=True);q.add_argument('--fail-on-review',action='store_true',help='Return exit status 3 when human review is required')
    q=sub.add_parser('annotation',help='Check GFF3, proteins and coordinates')
    q.add_argument('--assembly',required=True);q.add_argument('--gff',required=True);q.add_argument('--faa');q.add_argument('--cds');q.add_argument('--output')
    q=sub.add_parser('changes',help='Conservative direct FASTA change detection')
    q.add_argument('before');q.add_argument('after');q.add_argument('--gff');q.add_argument('--output')
    q.add_argument('--assume-collinear',action='store_true',help='Allow direct multi-SNV calls without an alignment (potentially misleading for indels)')
    q=sub.add_parser('paf-changes',help='Parse minimap2 PAF with cs tags')
    q.add_argument('paf');q.add_argument('--min-mapq',type=int,default=20);q.add_argument('--before');q.add_argument('--after');q.add_argument('--gff');q.add_argument('--output')
    q=sub.add_parser('normalize-indels',help='Reference-left-normalize simple indels, with explicit unresolved cases')
    q.add_argument('variants_json',help='JSON variant list or VCF');q.add_argument('--reference',required=True);q.add_argument('--output')
    return p


COMMANDS={'scan','verify','diff','lift','seqcol','identity','snapshot','capture-run','resolve','release-check','audit',
          'annotation','changes','paf-changes','normalize-indels'}


def main(argv=None):
    argv=list(sys.argv[1:] if argv is None else argv)
    if argv==['--version']:
        from . import __version__
        print(f'assemblytrace {__version__}')
        return 0
    if argv and argv[0] not in COMMANDS and argv[0] not in ('-h','--help'):
        old=argparse.ArgumentParser(description='Legacy FASTA identity comparison')
        old.add_argument('a');old.add_argument('b');old.add_argument('--output')
        args=old.parse_args(argv)
        args.command='legacy'
        _preflight(args)
        _json(compare(args.a,args.b),args.output);return 0
    args=_parser().parse_args(argv)
    if args.command=='scan':
        from .project import run_project
        r=run_project(args.project,args.out_dir,k=args.k,threads=args.threads,full_hash=args.full_hash,
                      name=args.name,quiet=args.quiet,latest=args.latest,license=args.license,
                      command=['assemblytrace',*argv])
        print(json.dumps({'status':r['verdict']['status'],'versions':len(r['graph']['versions']),
                          'artefacts':len(r['attributions']),'out_dir':args.out_dir}))
        return 2 if r['verdict']['status']=='fail' else (3 if args.fail_on_review and r['verdict']['status']=='review' else 0)
    if args.command=='verify':
        from .prov import verify_lock
        lock=Path(args.lock) if args.lock else Path(args.project)/'assemblytrace.lock.json'
        if not lock.is_file():raise FileNotFoundError(f'Lockfile not found: {lock}')
        lock_data=json.loads(lock.read_text(encoding='utf-8'))
        if args.output:
            validate_output_paths([lock]+[Path(args.project)/e['path'] for e in lock_data.get('artefacts',[])],[Path(args.output)])
        r=verify_lock(args.project,lock_data)
        _json(r,args.output)
        return 0 if r['status']=='pass' else 2
    if args.command=='diff':
        if args.output:validate_output_paths([Path(args.a),Path(args.b)],[Path(args.output)])
        r,_,_=_pair_from_files(args.a,args.b,k=args.k,with_kmers=not args.no_kmers)
        _json(r,args.output);return 0
    if args.command=='lift':
        from .lift import lift_pair,kind_of
        from .core import load
        outs=[Path(args.output)]+([Path(args.unmapped)] if args.unmapped else [])
        validate_output_paths([Path(args.input),Path(args.src),Path(args.dst)],outs)
        pair,_,_=_pair_from_files(args.src,args.dst,with_kmers=False)
        stats,unmapped=lift_pair(kind_of(args.input),args.input,args.output,pair,load(args.dst),reference=Path(args.dst).name)
        if args.unmapped:atomic_write_text(Path(args.unmapped),''.join(unmapped))
        print(json.dumps({'lifted':stats,'unmapped':len(unmapped),'events':len(pair['events'])}))
        return 0
    if args.command=='seqcol':
        from . import seqcol as sc
        obj=sc.level2(args.a)
        r={'seqcol_digest':sc.level0(obj),'level1':sc.level1(obj)}
        if args.level==2:r['level2']=obj
        if args.level==0:r={'seqcol_digest':r['seqcol_digest']}
        if args.output:validate_output_paths([Path(args.a)],[Path(args.output)])
        _json(r,args.output);return 0
    if args.command not in ('release-check','audit'):_preflight(args)
    if args.command=='identity':_json(identity_mapping(args.a,args.b),args.output)
    elif args.command=='snapshot':_json(capture_manifest(args.assembly,args.artifact,args.output))
    elif args.command=='capture-run':
        cmd=args.argv[1:] if args.argv and args.argv[0]=='--' else args.argv
        _json(capture_run(args.assembly,cmd,args.artifact,args.output))
    elif args.command=='resolve':_json(resolve_manifest(args.manifest,args.assembly),args.output)
    elif args.command in ('release-check','audit'):
        found=discover_project(args.project_dir,assembly=args.assembly) if args.project_dir else {}
        assembly=args.assembly or found.get('assembly')
        if not assembly:raise ValueError('Provide --assembly or --project-dir')
        _preflight(args,found)
        r=audit_release(assembly,gff=args.gff or found.get('gff'),faa=args.faa or found.get('faa'),
                        cds=args.cds,quast=args.quast or found.get('quast'),busco=args.busco or found.get('busco'),
                        manifest=args.manifest,checksums=args.checksums or found.get('checksums'),expected=args.expect)
        if found:r['discovered_files']=found
        write_reports(r,args.out_dir)
        print(json.dumps({'status':r['status'],'out_dir':args.out_dir,'issue_counts':r['issue_counts']}))
        return 2 if r['status']=='fail' else (3 if args.fail_on_review and r['status']=='review' else 0)
    elif args.command=='annotation':_json(audit_annotation(args.assembly,args.gff,faa=args.faa,cds=args.cds),args.output)
    elif args.command=='changes':
        r=compare_changes(args.before,args.after,assume_collinear=args.assume_collinear)
        if args.gff:r=_with_annotation(r,args.gff)
        _json(r,args.output)
    elif args.command=='paf-changes':
        r=parse_cs_paf(args.paf,min_mapq=args.min_mapq,before=args.before,after=args.after)
        if args.gff:r=_with_annotation(r,args.gff)
        _json(r,args.output)
    elif args.command=='normalize-indels':
        variants=load_variants(args.variants_json)
        _json(normalize_variants(variants,args.reference),args.output)
    return 0

def cli_entry(argv=None):
    """User-facing entry point: report input failures without Python tracebacks."""
    argv=list(sys.argv[1:] if argv is None else argv)
    previous=[]
    try:
        previous=[p for p in _requested_outputs(argv) if p.is_file()]
        return main(argv)
    except (OSError, EOFError, ValueError, RuntimeError, UnicodeError, KeyError) as exc:
        print(f'assemblytrace: {type(exc).__name__}: {exc}', file=sys.stderr)
        for path in previous:
            print('assemblytrace: Destination already exists and may contain a previous '
                  f'or incomplete result: {path}; do not treat it as the result of this failed invocation.',
                  file=sys.stderr)
        return 2


if __name__=='__main__':
    raise SystemExit(cli_entry())
