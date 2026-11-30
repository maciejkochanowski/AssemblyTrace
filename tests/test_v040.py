"""Independent contract tests for evidence parsing and allele counting."""
from pathlib import Path
import gzip
import struct
import pytest


def _write_bam(path: Path, reference: str, records: list[tuple]):
    """Minimal independent BAM encoder from SAM v1 specification for test fixtures.

    This writer is deliberately separate from production decoder. Records are
    (name, flag, pos_1based, mapq, cigar, seq, qual), where qual is Phred text.
    """
    code = {'M':0,'I':1,'D':2,'N':3,'S':4,'H':5,'P':6,'=':7,'X':8}
    base = {'=':0,'A':1,'C':2,'M':3,'G':4,'R':5,'S':6,'V':7,'T':8,'W':9,'Y':10,'H':11,'K':12,'D':13,'B':14,'N':15}
    import re
    header = f'@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:{len(reference)}\n'.encode()
    raw = b'BAM\1' + struct.pack('<i',len(header)) + header
    raw += struct.pack('<i',1) + struct.pack('<i',4) + b'ctg\0' + struct.pack('<i',len(reference))
    for name,flag,pos,mapq,cigar,seq,qual in records:
        ops = [(int(n),op) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]
        cigar_bytes = b''.join(struct.pack('<I',(n<<4)|code[op]) for n,op in ops)
        packed = bytes((base[seq[i].upper()]<<4)|(base[seq[i+1].upper()] if i+1<len(seq) else 0) for i in range(0,len(seq),2))
        q = bytes(ord(ch)-33 for ch in qual)
        read_name = (name+'\0').encode()
        body = struct.pack('<iiBBHHHiiii',0,pos-1,len(read_name),mapq,0,len(ops),flag,len(seq),-1,-1,0)
        body += read_name+cigar_bytes+packed+q
        raw += struct.pack('<i',len(body)) + body
    # BAM requires BGZF, not ordinary gzip. The independent encoder above
    # remains unchanged; only the compression container is delegated.
    from Bio.bgzf import BgzfWriter
    with BgzfWriter(str(path),'wb') as f: f.write(raw)


def _sam(tmp_path, reference, records):
    p=tmp_path/'reads.sam'
    lines=[f'@SQ\tSN:ctg\tLN:{len(reference)}']
    for name,flag,pos,mapq,cigar,seq,qual in records:
        lines.append(f'{name}\t{flag}\tctg\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t{seq}\t{qual}')
    p.write_text('\n'.join(lines)+'\n')
    return p











def test_repeat_indel_placement_is_not_claimed_unique(tmp_path):
    """A locally repeat-shiftable indel must carry an ambiguity marker."""
    from assemblytrace.change import parse_cs_paf
    before=tmp_path/'before.fa';before.write_text('>hap1\nAAAATTTT\n>hap2\nATCTTCTTC\n')
    after=tmp_path/'after.fa';after.write_text('>hap1\nAAAATTTTT\n>hap2\nATCTTC\n')
    paf=tmp_path/'test.paf'
    paf.write_text('hap1\t9\t0\t9\t+\thap1\t8\t0\t8\t8\t9\t60\tcs:Z::4+t:4\n'
                   'hap2\t6\t0\t6\t+\thap2\t9\t0\t9\t6\t9\t60\tcs:Z::3-ttc:3\n')
    r=parse_cs_paf(paf,before=before,after=after)
    assert not r['unresolved']
    assert [v['type'] for v in r['variants']]==['INS','DEL']
    assert all(v['placement_ambiguity']=='repeat_context' for v in r['variants'])


