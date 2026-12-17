#!/usr/bin/env python3
"""Extract dbPTM cysteine datasets from the official download archives. No API."""
import csv, io, zipfile, tarfile, hashlib, re, argparse
from pathlib import Path
from collections import defaultdict, Counter

AA = set('ACDEFGHIKLMNPQRSTVWY')
def write(path, fields, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.writer(f); w.writerow(fields); w.writerows(rows)
def archives(paths):
    seen={}
    for path in paths:
        with zipfile.ZipFile(path) as z:
            for info in z.infolist():
                if info.is_dir(): continue
                raw=z.read(info); name=re.sub(r' \(\d+\)(?=\.(?:tgz|gz)$)', '',Path(info.filename).name)
                digest=hashlib.sha256(raw).hexdigest()
                if name in seen:
                    if seen[name]!=digest:
                        raise ValueError(f'Conflicting archive: {name}')
                    continue
                seen[name]=digest
                with tarfile.open(fileobj=io.BytesIO(raw),mode='r:*') as tar:
                    yield name, path.name, digest, tar
def bench_type(name):
    p=name.removesuffix('.tgz')
    if p.startswith('PhosphorylationBy'):return p.replace('PhosphorylationBy','Phosphorylation by ')
    return {'Gamma-carboxyglutamic-acid':'Gamma-carboxyglutamic acid',
        'C-linkedGlycosylation':'C-linked Glycosylation','N-linkedGlycosylation':'N-linked Glycosylation',
        'O-linkedGlycosylation':'O-linked Glycosylation'}.get(p,p)
def fasta(file):
    h=None; seq=[]
    for line in file:
        line=line.decode().strip()
        if line.startswith('>'):
            if h is not None:yield h,''.join(seq)
            h=line[1:];seq=[]
        elif line:seq.append(line)
    if h is not None:yield h,''.join(seq)
def exp_rows(tar):
    for m in tar:
        if m.isfile():
            for raw in tar.extractfile(m):
                e,ac,p,ptm,pub,seq=raw.decode().rstrip('\r\n').split('\t')
                yield e,ac,int(p),ptm,pub,seq.strip()
def center(seq):
    if len(seq) in (15,21):return seq[len(seq)//2]
    return ''
def pep(seq):
    return seq[len(seq)//2-2:len(seq)//2+3] if len(seq)>=5 else ''
def positions(p,seq):
    mid=len(seq)//2
    for i,c in enumerate(seq):
        if c!='-' and p+i-mid>=1:yield p+i-mid,c
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--exp',nargs='+',required=True,type=Path);ap.add_argument('--bench',nargs='+',required=True,type=Path)
    ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();o=a.out;o.mkdir(parents=True,exist_ok=True)
    manifest=[]; bench={}; btypes=Counter(); b_all=Counter()
    for n,origin,digest,t in archives(a.bench):
        ptm=bench_type(n); local=Counter()
        for m in t:
            if not m.isfile():continue
            match=re.search(r'_(pos|neg)\.fasta$',m.name)
            if not match:raise ValueError(m.name)
            label=match.group(1)
            for h,seq in fasta(t.extractfile(m)):
                e,p=h.rsplit('_',1);p=int(p)
                local[label]+=1
                if center(seq)=='C':
                    k=e,p,ptm,label
                    if k in bench and bench[k]!=seq:raise ValueError(f'Conflicting benchmark sequences: {k}')
                    bench[k]=seq; local[label+' C']+=1
        manifest.append(('Benchmark',n,origin,digest,ptm,local['pos']+local['neg'],local['pos'],local['neg'],local['pos C'],local['neg C'],0,0))
    # Keep only relevant entries in memory, and all experimental annotation rows at C and rows with empty windows.
    be={x[0] for x in bench}; entry_acs=defaultdict(set); exp={}; blank=[]; ac_c_positions=defaultdict(set)
    for n,origin,digest,t in archives(a.exp):
        local=Counter(); ptm=n.removesuffix('.gz')
        for e,ac,p,typ,pub,seq in exp_rows(t):
            local['total']+=1
            if e in be:entry_acs[e].add(ac)
            if not center(seq):
                blank.append((e,ac,p,typ,pub,seq));local['unknown']+=1
            elif center(seq)=='C':
                local['C']+=1
                if len(seq)!=21:local['short']+=1
                k=ac,p,typ
                if k in exp and exp[k][2]!=seq:raise ValueError(f'Conflicting experimental windows: {k}')
                exp[k]=(e,pub,seq,'source window')
        manifest.append(('Experimental',n,origin,digest,ptm,local['total'],'','',local['C'],'',local['unknown'],local['short']))
    # Recover empty windows only if same accession and position is covered by another experimental window.
    blank_positions=defaultdict(set)
    for e,ac,p,typ,pub,seq in blank:blank_positions[ac].add(p)
    candidates=defaultdict(lambda:defaultdict(set))
    # Keep sequence segments for blank sites and for short-protein example discovery.
    positive_acs={k[0] for k in exp}; relevant_acs=positive_acs|set(blank_positions)
    # candidate sequence reconstruct using PTM records, excluding records for unrelated accession
    seq_maps=defaultdict(dict); seq_conf=defaultdict(set); starts=set(); ends=defaultdict(set); exp_ann=defaultdict(set)
    def add_segment(ac,p,seq):
        if not center(seq):return
        m=seq_maps[ac]; mid=len(seq)//2
        if seq[0]=='-' and p-mid<=0 and seq[:max(0,mid-p+1)]=='-'*max(0,mid-p+1): starts.add(ac)
        if seq[-1]=='-' and seq.rstrip('-'):ends[ac].add(p+len(seq.rstrip('-'))-1-mid)
        for i,c in positions(p,seq):
            if i in m and m[i]!=c:seq_conf[ac].add(i)
            else:m[i]=c
    for n,origin,digest,t in archives(a.exp):
        for e,ac,p,typ,pub,seq in exp_rows(t):
            if ac in relevant_acs:
                exp_ann[ac].add(p)
                if center(seq):
                    add_segment(ac,p,seq)
                    if ac in blank_positions and any(abs(q-p)<=len(seq)//2 for q in blank_positions[ac]):
                        for q in blank_positions[ac]:
                            if abs(q-p)<=len(seq)//2:
                                idx=q-p+len(seq)//2;c=seq[idx]
                                if c!='-':candidates[ac][q].add(c)
    blank_audit=[]; recovered=0
    for e,ac,p,typ,pub,seq in blank:
        cs=candidates[ac][p]; status='unresolved'; actual=''
        if len(cs)==1:
            actual=next(iter(cs));status='resolved from overlapping experimental window'
            if actual=='C':
                vals={i:c for i,c in seq_maps[ac].items() if i not in seq_conf[ac]}; win=''.join(vals.get(i,'-' if i<1 or (len(ends[ac])==1 and i>next(iter(ends[ac]))) else '?') for i in range(p-10,p+11))
                if '?' in win: # use complete 5-mer if available
                    win=''.join(vals.get(i,'-' if i<1 or (len(ends[ac])==1 and i>next(iter(ends[ac]))) else '?') for i in range(p-2,p+3))
                exp.setdefault((ac,p,typ),(e,pub,win,status));recovered+=1
        elif len(cs)>1:status='conflicting residues'
        blank_audit.append((ac,e,p,typ,pub,actual,status))
    counts=Counter(k[2] for k in exp); keep={t for t,c in counts.items() if c>=3}
    def getac(e):
        # Do not silently collapse isoforms; accession can be mapped only when unique.
        x=entry_acs[e]
        return next(iter(x)) if len(x)==1 else ''
    # compare by exact source entry and site; also compare known accession when unambiguous.
    pos_entry={(v[0],k[1],k[2]) for k,v in exp.items()}
    pos_entry_any={(e,p) for e,p,t in pos_entry}
    benchpos={(e,p,t) for e,p,t,l in bench if l=='pos'}
    benchpos_any={(e,p) for e,p,t in benchpos}
    exp_ac_any={(ac,p) for ac,p,t in exp}
    negatives={}; rawneg={}; conflicts=[]; cross=[]
    for k,seq in bench.items():
        e,p,t,l=k
        if l!='neg':continue
        rawneg[k]=seq;ac=getac(e)
        same=(e,p,t) in pos_entry or (e,p,t) in benchpos or (ac,p,t) in exp
        if same:conflicts.append((e,ac,p,t,seq,'same PTM positive'));continue
        negatives[k]=seq
        if (e,p) in pos_entry_any or (e,p) in benchpos_any or (ac,p) in exp_ac_any:
            cross.append((e,ac,p,t,seq,'positive for another PTM; exclude from binary peptides'))
    header=['UniProt_ID','Position','AA','PTM_type']
    def sortedkeys(x):return sorted(x,key=lambda k:(k[2].lower(),k[0],k[1]))
    write(o/'Task1_C_Positive.csv',header,[(ac,p,'C',t) for ac,p,t in sortedkeys(exp) if t in keep])
    # Like captain's benchmark file, original FASTA UniProt entry names, not guessed accessions.
    write(o/'Task2_C_Benchmark_Negative.csv',header,[(e,p,'C','!'+t) for e,p,t,l in sortedkeys(negatives)])
    write(o/'Task2_C_Benchmark_Negative_RAW.csv',header,[(e,p,'C','!'+t) for e,p,t,l in sortedkeys(rawneg)])
    write(o/'Benchmark_C_Positive_reference.csv',header,[(e,p,'C',t) for e,p,t in sortedkeys(benchpos)])
    write(o/'C_experimental_sites_audit.csv',['UniProt_ID','Protein_Entry','Position','AA','PTM_type','PubMed_ID','Window','Evidence'],[(ac,exp[k][0],p,'C',t,exp[k][1],exp[k][2],exp[k][3]) for k in sortedkeys(exp) for ac,p,t in [k]])
    write(o/'C_benchmark_sites_audit.csv',['Protein_Entry','UniProt_accession_if_unique','Position','AA','PTM_type','Benchmark_label','Window'],[(e,getac(e),p,'C',t,l,bench[(e,p,t,l)]) for e,p,t,l in sortedkeys(bench)])
    write(o/'C_conflicts_same_PTM.csv',['Protein_Entry','UniProt_accession_if_unique','Position','PTM_type','Window','Reason'],conflicts)
    write(o/'C_conflicts_other_PTM.csv',['Protein_Entry','UniProt_accession_if_unique','Position','PTM_type','Window','Reason'],cross)
    write(o/'C_missing_windows_audit.csv',['UniProt_ID','Protein_Entry','Position','PTM_type','PubMed_ID','Resolved_AA','Status'],blank_audit)
    write(o/'C_archive_manifest.csv',['Dataset','Archive','Outer_zip','SHA256','PTM_type','Records_total','Benchmark_pos_total','Benchmark_neg_total','C_pos_from_window','C_neg_from_window','Missing_or_nonstandard_window','Short_15mer_C'],manifest)
    # Protein mapping audit.
    write(o/'C_benchmark_ID_mapping.csv',['Protein_Entry','UniProt_accession_if_unique','Experimental_accession_candidates'],[(e,getac(e),';'.join(sorted(entry_acs[e]))) for e in sorted(be)])
    # 5mers are strictly real standard amino acids (no padding or unresolved residues).
    peps=[]; rejects=[]; crosskeys={(r[0],r[2],r[3]) for r in cross}
    for ac,p,t in sortedkeys(exp):
        if t not in keep:continue
        e,pub,s,source=exp[(ac,p,t)]; peptide=pep(s)
        row=(ac,e,p,'C',t,peptide,'Positive','Experimental')
        (peps if len(peptide)==5 and set(peptide)<=AA and peptide[2]=='C' else rejects).append(row)
    for e,p,t,l in sortedkeys(negatives):
        if (e,p,t) in crosskeys:continue
        peptide=pep(negatives[(e,p,t,l)])
        row=(getac(e) or e,e,p,'C','!'+t,peptide,'Negative','Benchmark')
        (peps if len(peptide)==5 and set(peptide)<=AA and peptide[2]=='C' else rejects).append(row)
    cols=['UniProt_ID','Protein_Entry','Position','AA','PTM_type','Peptide','Label','Source']
    write(o/'C_Peptides_Length_5.csv',cols,peps);write(o/'C_Peptides_Length_5_excluded.csv',cols,rejects)
    # 5-mer sequence collisions irrespective of protein / PTM: report rather than silently discard.
    pl=defaultdict(Counter)
    for r in peps:pl[r[5]][r[6]]+=1
    write(o/'C_Peptides_Length_5_label_consistent.csv',cols,[r for r in peps if not (pl[r[5]]['Positive'] and pl[r[5]]['Negative'])])
    write(o/'C_Peptide_label_collisions.csv',['Peptide','Positive_rows','Negative_rows'],[(p,v['Positive'],v['Negative']) for p,v in sorted(pl.items()) if v['Positive'] and v['Negative']])
    # Complete proteins reconstructed exclusively from consistent overlapping EXP windows
    # with explicit C-terminus padding, and known position 1 covered; not independently canonical-verified.
    examples=[]; generated=[]; complete_sequences=[]
    b_by_entry=defaultdict(list)
    for (e,p,t,l),seq in bench.items():b_by_entry[e].append((p,t,l,seq))
    for ac,m in seq_maps.items():
        if ac not in positive_acs or seq_conf[ac] or len(ends[ac])!=1:continue
        end=next(iter(ends[ac]))
        if set(m)!=set(range(1,end+1)) or set(m.values())-AA:continue
        cs=[p for p,c in sorted(m.items()) if c=='C']
        if not cs:continue
        er={v[0] for k,v in exp.items() if k[0]==ac}
        if len(er)!=1:continue
        e=next(iter(er))
        # Benchmark windows must agree with the reconstructed accession (not just the entry name).
        if any(any(m.get(i)!=c for i,c in positions(p,seq)) for p,t,l,seq in b_by_entry[e]):continue
        pp={p for x,p,t in exp if x==ac} | {p for x,p,t in benchpos if x==e}
        nn={p for x,p,t,l in negatives if x==e}
        classes=[('Positive' if p in pp else 'Benchmark negative' if p in nn else 'Annotated/unclassified' if p in exp_ann[ac] else 'Generated negative') for p in cs]
        if 'Annotated/unclassified' in classes:continue
        if 'Positive' in classes and 'Generated negative' in classes:
            sequence=''.join(m[i] for i in range(1,end+1))
            complete_sequences.append((ac,e,sequence))
            for p,label in zip(cs,classes):
                if label=='Generated negative':
                    peptide=sequence[p-3:p+2] if 3<=p<=end-2 else ''
                    generated.append((ac,e,p,'C','!!Generated',peptide,'Negative','Generated from reconstructed experimental windows'))
        if 'Positive' in classes and 'Benchmark negative' in classes and 'Generated negative' in classes:
            examples.append((len(cs),ac,e,end,cs,classes))
    write(o/'C_Generated_Negative_supplement.csv',cols,sorted(generated))
    write(o/'Task2_C_Generated_Negative_candidates.csv',header,[(r[0],r[2],r[3],r[4]) for r in sorted(generated)])
    write(o/'C_Reconstructed_Protein_sequences.csv',['UniProt_ID','Protein_Entry','Sequence'],sorted(complete_sequences))
    print('reconstructed proteins with generated negative',len(complete_sequences),'generated rows',len(generated))
    print('example candidates',[(ac,e,end,Counter(c)) for _,ac,e,end,cs,c in sorted(examples,reverse=True)[:25]])
    if examples:
        # Prefer a human globular intracellular protein over a disulfide-rich secreted protein (albumin).
        candidates=[x for x in examples if x[2].endswith('_HUMAN') and not x[2].startswith(('ALBU_','APO','IG','CO','FIB','CFA'))]
        _,ac,e,end,cs,classes=max(candidates or examples)
        s=''.join(seq_maps[ac][i] for i in range(1,end+1))
        rows=[]
        for p,label in zip(cs,classes):
            ts=sorted({t for x,q,t in exp if x==ac and q==p}|{t for x,q,t in benchpos if x==e and q==p}) if label=='Positive' else sorted({'!'+t for x,q,t,l in negatives if x==e and q==p}) if label=='Benchmark negative' else ['!!Generated']
            rows.append((ac,e,p,'C',';'.join(ts),s[max(0,p-3):p+2] if 3<=p<=end-2 else '',label))
        write(o/'C_Example_Protein.csv',['UniProt_ID','Protein_Entry','Position','AA','PTM_type','Peptide_5','Category'],rows)
        write(o/'C_Example_Protein_sequence.csv',['UniProt_ID','Sequence'],[(ac,s)])
        print('example',ac,e,end,Counter(classes))
    negcounts=Counter(k[2] for k in negatives);bcpos=Counter(k[2] for k in bench if k[3]=='pos');bcneg=Counter(k[2] for k in rawneg)
    write(o/'C_PTM_summary.csv',['PTM_type','Experimental_C','Task1_included','Benchmark_pos_C','Benchmark_neg_C_raw','Benchmark_neg_C_clean','Binary_peptide_positive','Binary_peptide_negative'],[(t,counts[t],int(t in keep),bcpos[t],bcneg[t],negcounts[t],sum(r[4]==t for r in peps),sum(r[4]=='!'+t for r in peps)) for t in sorted(set(counts)|set(bcpos)|set(bcneg))])
    print('archives',Counter(x[0] for x in manifest),'experimental total',sum(x[5] for x in manifest if x[0]=='Experimental'))
    print('exp C',len(exp),'Task1',sum(c for t,c in counts.items() if t in keep),'types',len(keep),'blank',len(blank),'recovered C',recovered,'blank statuses',Counter(r[-1] for r in blank_audit))
    print('benchmark pos',len(benchpos),'rawneg',len(rawneg),'clean',len(negatives),'sameconf',len(conflicts),'cross',len(cross),'ID mapping',Counter('unique' if len(entry_acs[e])==1 else 'ambiguous' if entry_acs[e] else 'missing' for e in be))
    print('peps',Counter(r[6] for r in peps),'rejects',Counter(r[6] for r in rejects),'collisions',sum(1 for v in pl.values() if v['Positive'] and v['Negative']))
    print('PTMs',counts,'Benchmark neg counts',negcounts)
if __name__=='__main__':main()
