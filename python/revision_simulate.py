"""Genome-based R1 stress simulation independent of Marlin's EndModel and path simulator.

Generation and technical QC do not run an assembler. Locked datasets must not be scored before
the separate simulation protocol is frozen through validation_gate.py. Read names do not encode
source transcripts. Per-read source counts, signal/background identity and template offsets are
retained separately from the inference inputs.
"""
import argparse
import collections
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pysam

from transcript_matching import Transcript, chain_key, load_transcripts

ROOT = Path(__file__).resolve().parents[1]
DNA = np.frombuffer(b'ACGTN', dtype=np.uint8)
CODE = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b'ACGT'):
    CODE[b] = i
COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def load_annotation(path):
    tx = load_transcripts(path)
    genes = collections.defaultdict(list)
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        for line in f:
            if '\ttranscript\t' not in line:
                continue
            attrs = dict(re.findall(r'(?:^|;)\s*([^;\s]+)\s+"([^"]*)"', line.split('\t')[8]))
            tid, gid = attrs.get('transcript_id'), attrs.get('gene_id')
            if tid in tx and gid:
                genes[gid].append(tid)
    return tx, genes


def tx_sequence(tx, genome):
    seq = ''.join(genome.fetch(tx.chrom, s, e).upper() for s,e in tx.exons)
    return seq.translate(COMPLEMENT)[::-1] if tx.strand == '-' else seq


def altered(tx, rng, kind):
    ex = list(tx.exons)
    if kind == 'skip' and len(ex)>2:
        ex.pop(int(rng.integers(1,len(ex)-1)))
    elif kind == 'decoy_truncate' and len(ex)>2:
        ex = ex[1:] if rng.random()<.5 else ex[:-1]
    # Real ends are often deliberately distinct from supplied annotation coordinates.
    if kind in ('end','decoy_end') or (kind=='skip' and rng.random()<.5):
        for i, low in [(0,True),(-1,False)]:
            s,e = ex[i]
            maximum = min(80,(e-s)//3)
            if maximum >= 15:
                distance = int(rng.integers(15,maximum+1))
                ex[i] = (s+distance,e) if low else (s,e-distance)
    return Transcript(tx.chrom,tx.strand,tuple(ex))


def planted_models(row, templates, rng):
    ids = list(row['templates'])
    rng.shuffle(ids)
    base = [templates[t] for t in ids]
    prefix = row['simulation_gene_id']
    truth = {prefix+'.t0':base[0]}
    origins = {prefix+'.t0':'reference_template'}
    n_true = 1 if row['calibration_control'] else int(rng.choice([2,3,4],p=[.3,.5,.2]))
    for i in range(1,n_true):
        for attempt in range(100):
            source = base[int(rng.integers(len(base)))]
            kind = 'skip' if i%2 else ('end' if attempt%2 else 'reference_template')
            candidate = source if kind=='reference_template' else altered(source,rng,kind)
            if candidate not in truth.values() and sum(e-s for s,e in candidate.exons)>=150:
                truth[prefix+f'.t{i}'] = candidate
                origins[prefix+f'.t{i}'] = kind
                break
        else:
            raise ValueError(f'{prefix}: cannot construct registered number of distinct transcript structures')
    weights = rng.dirichlet(np.full(len(truth),.7))
    annotation = dict(truth)
    regime = row['annotation_regime']
    if regime=='withheld' and len(truth)>1:
        n_hold = max(1,int(round(.4*len(truth))))
        hold = rng.choice(list(truth),size=min(n_hold,len(truth)-1),replace=False)
        for t in hold:
            annotation.pop(t)
    if not row['calibration_control']:
        # Add at most two unexpressed reference structures, avoiding aliases of planted molecules.
        for t in ids:
            if templates[t] not in truth.values() and len([k for k in annotation if '.dormant' in k])<2:
                annotation[prefix+f'.dormant{len(annotation)}'] = templates[t]
    if regime=='overannotated' and not row['calibration_control']:
        for i in range(3):
            for attempt in range(100):
                source = base[int(rng.integers(len(base)))]
                candidate = altered(source,rng,'decoy_truncate' if i%2 else 'decoy_end')
                if candidate not in truth.values() and candidate not in annotation.values():
                    annotation[prefix+f'.decoy{i}'] = candidate
                    break
            else:
                raise ValueError(f'{prefix}: cannot construct three distinct decoys')
    return truth,annotation,dict(zip(truth,weights)),origins


def write_gtf(path, models, gene_of):
    genes = collections.defaultdict(list)
    for tid, tx in models.items():
        genes[gene_of[tid]].append((tid,tx))
    with open(path,'w') as f:
        f.write('# R1 independently generated transcript structures; genomic coordinates GRCh38\n')
        for gene, rows in sorted(genes.items(),key=lambda kv:(kv[1][0][1].chrom,min(x.start for _,x in kv[1]))):
            first = rows[0][1]
            start,end = min(x.start for _,x in rows),max(x.end for _,x in rows)
            f.write(f'{first.chrom}\tR1\tgene\t{start+1}\t{end}\t.\t{first.strand}\t.\tgene_id "{gene}";\n')
            for tid,tx in sorted(rows):
                attrs = f'gene_id "{gene}"; transcript_id "{tid}";'
                f.write(f'{tx.chrom}\tR1\ttranscript\t{tx.start+1}\t{tx.end}\t.\t{tx.strand}\t.\t{attrs}\n')
                for i,(s,e) in enumerate(tx.exons,1):
                    f.write(f'{tx.chrom}\tR1\texon\t{s+1}\t{e}\t.\t{tx.strand}\t.\t{attrs} exon_number "{i}";\n')


def sample_fragment(length, profile, rng):
    minimum,scale,decay = profile['full_length_probability']
    if rng.random()<minimum+scale*np.exp(-length/decay):
        return 0,length,'full'
    a,b = profile['retained_fraction_beta']
    span = min(length-1,max(120,int(length*rng.beta(a,b))))
    mode = rng.choice(['three_prime','internal','five_prime'],p=[.55,.30,.15])
    jitter = int(rng.choice([0,1,2,5,10],p=[.75,.08,.07,.05,.05]))
    if mode=='three_prime':
        end = max(span,length-jitter)
        return end-span,end,mode
    if mode=='five_prime':
        start = min(jitter,length-span)
        return start,start+span,mode
    start = int(rng.integers(0,length-span+1))
    return start,start+span,mode


def mutate(sequence, profile, rng):
    code = CODE[np.frombuffer(sequence.encode('ascii'),dtype=np.uint8)]
    n = len(code)
    multiplier = np.full(n,float(rng.lognormal(-.5*.35**2,.35)))
    if n>=4:
        starts = (code[:-3]==code[1:-2]) & (code[:-3]==code[2:-1]) & (code[:-3]==code[3:])
        hp = np.zeros(n,bool)
        for offset in range(4):
            hp[offset:offset+len(starts)] |= starts
        multiplier[hp] *= 2
    if n>=100 and rng.random()<profile['burst_probability']:
        width = int(rng.integers(30,min(100,n)+1))
        start = int(rng.integers(0,n-width+1))
        multiplier[start:start+width] *= 4
    sub,delete,insert = [rng.random(n)<np.minimum(.35,rate*multiplier) for rate in profile['errors_sub_del_ins']]
    changed = code.copy()
    changed[sub] = (changed[sub]+rng.integers(1,4,int(sub.sum())))%4
    retained = changed[~delete]
    insertion = insert[~delete]
    positions = np.cumsum(1+insertion)-1-insertion
    result = np.empty(len(retained)+int(insertion.sum()),dtype=np.uint8)
    result[positions] = retained
    result[positions[insertion]+1] = rng.integers(0,4,int(insertion.sum()))
    return DNA[result].tobytes().decode(),dict(sub=int((sub&~delete).sum()),deletion=int(delete.sum()),insertion=int(insertion.sum()))


def generate(protocol_path,dataset):
    protocol_path = Path(protocol_path).resolve()
    p = json.loads(protocol_path.read_text())
    d = p['datasets'][dataset]
    out = ROOT/p['output_root']/dataset
    if (out/'generated.json').exists():
        old = json.loads((out/'generated.json').read_text())
        if old['protocol_sha256']!=sha(protocol_path):
            raise ValueError('registered protocol changed after generation')
        print(f'{dataset}: already generated; unchanged protocol',flush=True)
        return
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError(f'{out}: incomplete existing generation; inspect it before retrying')
    annotation_path = ROOT/p['inputs']['annotation']['path']
    reference_path = ROOT/p['inputs']['reference']['path']
    if sha(annotation_path)!=p['inputs']['annotation']['sha256'] or sha(reference_path)!=p['inputs']['reference']['sha256']:
        raise ValueError('reference or annotation changed after registration')
    templates,_ = load_annotation(annotation_path)
    genome = pysam.FastaFile(str(reference_path))
    structure_rng = np.random.default_rng(p['structure_seeds'][d['split']])
    read_rng = np.random.default_rng(d['read_seed'])
    profile = p['profiles'][d['profile']]
    roster = [r for r in p['roster'] if r['split']==d['split']]
    truth, annotation, weights, origins, gene_of, gene_models = {},{},{},{},{},{}
    for row in roster:
        t,a,w,o = planted_models(row,templates,structure_rng)
        truth.update(t); annotation.update(a); weights.update(w); origins.update(o)
        gene_models[row['simulation_gene_id']] = list(t)
        gene_of.update({tid:row['simulation_gene_id'] for tid in set(t)|set(a)})
    sequences = {tid:tx_sequence(t,genome) for tid,t in truth.items()}
    if any(len(s)<150 or s.count('N')/len(s)>.02 for s in sequences.values()):
        raise ValueError('template sequence fails preregistered technical length/N-content check')
    write_gtf(out/'planted_molecules.gtf',truth,gene_of)
    write_gtf(out/'annotation.gtf',annotation,gene_of)
    counts = collections.Counter()
    metrics = collections.Counter()
    read_number = 0
    with gzip.open(out/'reads.fastq.gz','wt',compresslevel=1) as fq, gzip.open(out/'read_to_isoform.tsv.gz','wt',compresslevel=1) as mapping:
        mapping.write('read_id\ttranscript_id\tgene_id\tcomponent\tstart\tend\tmode\treversed\n')

        def emit(seq,tid,gid,component,start,end,mode):
            nonlocal read_number
            mutated,errors = mutate(seq,profile,read_rng)
            reverse = bool(read_rng.random()<.5)
            if reverse:
                mutated = mutated.translate(COMPLEMENT)[::-1]
            name = f'R1_{dataset}_{read_number:09d}'
            quality = chr(33+profile['quality_phred'])*len(mutated)
            fq.write(f'@{name}\n{mutated}\n+\n{quality}\n')
            mapping.write(f'{name}\t{tid}\t{gid}\t{component}\t{start}\t{end}\t{mode}\t{int(reverse)}\n')
            read_number += 1
            metrics.update(errors)
            metrics['raw_bases'] += len(mutated)
            metrics[component+'_reads'] += 1
            if component=='signal':
                counts[tid] += 1
                metrics['mode_'+mode] += 1

        for i,row in enumerate(roster):
            gid = row['simulation_gene_id']; ids = gene_models[gid]
            allocated = read_rng.multinomial(row['depth'],[weights[t] for t in ids])
            for tid,n in zip(ids,allocated):
                template = sequences[tid]
                for _ in range(int(n)):
                    start,end,mode = sample_fragment(len(template),profile,read_rng)
                    seq = template[start:end]
                    tail_p = profile['polya_if_retained'] if end==len(template) else .015
                    if read_rng.random()<tail_p:
                        seq += 'A'*min(100,12+int(read_rng.geometric(.07)))
                    emit(seq,tid,gid,'signal',start,end,mode)
            if (i+1)%20==0:
                print(f'{dataset}: generated {i+1}/{len(roster)} loci, {read_number} reads',flush=True)
        n_artifacts = int(round(read_number*p['background_fraction']/(1-p['background_fraction'])))
        all_ids = list(truth)
        for i in range(n_artifacts):
            if i%2:
                tids = read_rng.choice(all_ids,size=2,replace=False)
                seq = ''.join(sequences[t][int(len(sequences[t])*.2):int(len(sequences[t])*.65)] for t in tids)
                kind = 'chimera'
            else:
                row = roster[int(read_rng.integers(len(roster)))]
                size = min(int(read_rng.integers(250,1201)),row['end']-row['start'])
                start = int(read_rng.integers(row['start'],row['end']-size+1))
                seq = genome.fetch(row['chrom'],start,start+size).upper()
                kind = 'genomic_contamination'
            emit(seq,'__background','.', 'background',-1,-1,kind)
    genome.close()
    write_gtf(out/'truth.gtf',{t:v for t,v in truth.items() if counts[t]>0},gene_of)
    pd.DataFrame([dict(transcript=t,reads=counts[t],gene=gene_of[t],weight=weights[t],origin=origins[t],
                       annotation_exact=truth[t] in annotation.values(),annotation_chain=chain_key(truth[t]) in {chain_key(x) for x in annotation.values()},
                       length=len(sequences[t]),n_exons=len(truth[t].exons)) for t in truth]).to_csv(out/'truth_counts.tsv',sep='\t',index=False)
    # Minimal two-column table matches the repaired quantification evaluator's explicit count contract.
    pd.DataFrame([dict(transcript=t,reads=counts[t]) for t in truth]).to_csv(out/'truth_reads.tsv',sep='\t',index=False)
    generated = dict(schema=1,dataset=dataset,role=d['role'],protocol_path=str(protocol_path),protocol_sha256=sha(protocol_path),
                     generator_sha256=sha(__file__),seed=d['read_seed'],structure_seed=p['structure_seeds'][d['split']],
                     n_loci=len(roster),n_planted_transcripts=len(truth),n_observed_transcripts=sum(v>0 for v in counts.values()),
                     n_reads=read_number,counts=dict(metrics),files={f.name:sha(f) for f in out.iterdir() if f.is_file()},
                     outcome_scored=False)
    (out/'generated.json').write_text(json.dumps(generated,indent=2)+'\n')
    print(f'GENERATED {dataset}: {read_number} reads; no assembler or method scoring run',flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--protocol',type=Path,default=ROOT/'experiments/revision_r1/simulation_protocol.json')
    ap.add_argument('--dataset',required=True)
    a = ap.parse_args()
    generate(a.protocol,a.dataset)


if __name__=='__main__': main()
