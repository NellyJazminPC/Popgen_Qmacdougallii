#!/usr/bin/env python3
# Role: Preparation / format validation
# Input: Canonical 5,385 complete biallelic SNPs, 79 individuals, nine sites.
# Recorded software: Python 3.13.2; PLINK 2.0.0-a.7.6 M1 (14 Sep 2026).
# Parameters: Pooled MAF >= .05 (MAC >= 8) and separate MAC >= 3; no new GT filters.
# Outputs: Dataset VCF/BED/maps/counts and manifest under data/1.6.snp_outlier_detection.
# See the directory README and results/outliers/README.md for the full workflow.
"""Prepare validated outlier inputs without altering historical files.

Genotypes remain tied to VCF_ID; PLINK 2 supplies the BED conversion.
No selection tests, LD pruning, or new genotype-quality filters are applied.
"""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

SITES = ('CZ', 'MT', 'CY', 'MB', 'MC', 'LS', 'IT', 'CR', 'PZ')
ASSEMBLY = 'Qrob_PM1N'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def table(path, fields, rows):
    with Path(path).open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(fields)
        w.writerows(rows)


def read_metadata(path, samples):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    for col in ('VCF_ID', 'ID', 'SITE_NAME', 'ZONE'):
        require(all(row.get(col) for row in rows), f'Missing metadata {col}')
    for col in ('VCF_ID', 'ID'):
        require(len({r[col] for r in rows}) == len(rows), f'Duplicate metadata {col}')
    require({r['VCF_ID'] for r in rows} == set(samples), 'VCF/metadata sample sets differ')
    lookup = {r['VCF_ID']: r for r in rows}
    aligned = [lookup[s] for s in samples]
    for r in aligned:
        r['SITE'] = re.sub(r'^\d+', '', r['SITE_NAME'])
        r['SECTOR'] = r['ZONE']
        require(r['SITE'] in SITES, f'Unknown site {r["SITE"]}')
        want = 'NORTH' if r['SITE'] in SITES[:5] else 'SOUTH'
        require(r['SECTOR'] == want, f'Unexpected geographic sector: {r["ID"]}')
    require({r['SITE'] for r in aligned} == set(SITES), 'Missing sampling site')
    return aligned


def read_vcf(path, fasta):
    headers, samples, records = [], None, []
    index = {}
    with Path(str(fasta) + '.fai').open() as f:
        for line in f:
            a = line.split()
            index[a[0]] = tuple(map(int, a[1:]))
    seen_ids, seen_keys, seen_positions = set(), set(), set()
    with path.open() as f, fasta.open('rb') as ref:
        for line in f:
            if line.startswith('#'):
                headers.append(line.rstrip('\n'))
                if line.startswith('#CHROM'):
                    samples = line.rstrip().split('\t')[9:]
                    require(len(samples) == len(set(samples)), 'Duplicate VCF sample ID')
                continue
            require(samples is not None, 'Missing VCF header')
            a = line.rstrip().split('\t')
            require(len(a) == 9 + len(samples), 'VCF field count mismatch')
            chrom, pos, sid, ref_a, alt = a[:5]
            pos = int(pos)
            require(sid not in seen_ids and sid != '.', f'Duplicate/missing SNP_ID {sid}')
            require(re.fullmatch(r'loc\d+_pos\d+', sid), f'Unexpected locus ID {sid}')
            require(ref_a in 'ACGT' and len(ref_a) == 1 and alt in 'ACGT' and len(alt) == 1 and ref_a != alt,
                    f'Not a strict biallelic SNP: {sid}')
            key = f'{ASSEMBLY}:{chrom}:{pos}:{ref_a}:{alt}'
            require(key not in seen_keys and (chrom, pos) not in seen_positions, f'Duplicate variant position {sid}')
            require(chrom in index, f'Contig not in FASTA: {chrom}')
            length, offset, nbases, nbytes = index[chrom]
            require(1 <= pos <= length, f'Invalid position {sid}')
            p = pos - 1
            ref.seek(offset + (p // nbases) * nbytes + p % nbases)
            require(ref.read(1).decode().upper() == ref_a, f'FASTA REF mismatch: {sid}')
            fmt = a[8].split(':')
            require('GT' in fmt and 'DP' in fmt and 'CATG' in fmt, f'Missing GT/DP/CATG: {sid}')
            gt, depths, balances = [], [], []
            for call in a[9:]:
                parts = dict(zip(fmt, call.split(':')))
                require(re.fullmatch(r'[01][/|][01]', parts['GT']), f'Incomplete/non-diploid GT: {sid}')
                dose = sum(map(int, re.split(r'[/|]', parts['GT'])))
                gt.append(dose)
                dp = int(parts['DP'])
                require(dp >= 0, f'Negative depth: {sid}')
                depths.append(dp)
                catg = list(map(int, parts['CATG'].split(',')))
                require(len(catg) == 4 and min(catg) >= 0, f'Invalid CATG {sid}')
                if dose == 1:
                    rc, ac = catg['CATG'.index(ref_a)], catg['CATG'.index(alt)]
                    balances.append(ac / (rc + ac) if rc + ac else None)
            ac = sum(gt)
            an = 2 * len(samples)
            mac = min(ac, an-ac)
            records.append(dict(fields=a, key=key, sid=sid, locus=sid.split('_pos')[0],
                                chrom=chrom, pos=pos, ref=ref_a, alt=alt, gt=gt,
                                ac=ac, an=an, mac=mac, maf=mac/an, min_dp=min(depths),
                                n_dp_lt6=sum(d < 6 for d in depths), n_het=len(balances),
                                n_het_no_balance=sum(b is None for b in balances),
                                n_het_ab_outside=sum(b is not None and (b < .2 or b > .8) for b in balances)))
            seen_ids.add(sid); seen_keys.add(key); seen_positions.add((chrom,pos))
    require(records, 'Empty VCF')
    chrom_order = {c: i for i, c in enumerate(index)}
    records.sort(key=lambda r: (chrom_order[r['chrom']], r['pos']))
    return headers, samples, records


def verify_bed(prefix, records, samples):
    """Decode published SNP-major BED representation independently of PLINK."""
    bim = [l.split() for l in prefix.with_suffix('.bim').read_text().splitlines()]
    fam = [l.split() for l in prefix.with_suffix('.fam').read_text().splitlines()]
    bed = prefix.with_suffix('.bed').read_bytes()
    require(bed[:3] == b'\x6c\x1b\x01', 'Unexpected BED header')
    require(len(bim) == len(records), 'BED/BIM SNP count differs')
    require([x[1] for x in fam] == samples, 'PLINK reordered/renamed samples')
    lookup = {r['sid']: r for r in records}
    require({b[1] for b in bim} == set(lookup), 'PLINK changed SNP set')
    stride = (len(samples)+3)//4
    require(len(bed) == 3 + stride*len(bim), 'Unexpected BED byte count')
    mapping = []
    for j,b in enumerate(bim):
        r = lookup[b[1]]
        require(b[0] == r['chrom'] and int(b[3]) == r['pos'], 'PLINK changed coordinates')
        require({b[4],b[5]} == {r['ref'],r['alt']}, 'PLINK changed alleles')
        for i,dose in enumerate(r['gt']):
            code = (bed[3+j*stride+i//4] >> (2*(i%4))) & 3
            a1 = {0:2, 1:None, 2:1, 3:0}[code]
            expected = dose if b[4] == r['alt'] else 2-dose
            require(a1 == expected, f'BED genotype mismatch: {r["sid"]}/{samples[i]}')
        mapping.append([j+1,r['key'],r['sid'],b[4],b[5]])
    return mapping


def build(args):
    root = args.root.resolve()
    out = args.output.resolve()
    require(not out.exists(), f'Refusing to overwrite existing run: {out}')
    vcf = root/'data/1.3.assembly_variant_calling/filtered/qmacd_T01_qrob_NS79_biallelic_SNPs.vcf'
    meta = root/'metadata/Qmacdougallii_79ind_metadata.csv'
    fasta = root/'data/reference_genomes/Qrob_PM1N.fa'
    headers,samples,records = read_vcf(vcf,fasta)
    require(len(samples)==79 and len(records)==5385, 'Canonical dimensions are not 79 x 5385')
    aligned = read_metadata(meta,samples)
    groups = [[i for i,m in enumerate(aligned) if m['SITE']==site] for site in SITES]
    version = subprocess.run([str(args.plink2),'--version'],capture_output=True,text=True,check=True).stdout.strip()
    out.mkdir(parents=True)
    table(out/'samples.tsv', ['sample_index','VCF_ID','ID','SITE','SECTOR'],
          [[i+1,s,m['ID'],m['SITE'],m['SECTOR']] for i,(s,m) in enumerate(zip(samples,aligned))])
    table(out/'populations.tsv',['population_index','SITE','SECTOR','n_individuals','REF_count_column','ALT_count_column'],
          [[i+1,site,aligned[groups[i][0]]['SECTOR'],len(groups[i]),2*i+1,2*i+2] for i,site in enumerate(SITES)])
    cat_fields = ['variant_index','variant_key','SNP_ID','locus_id','CHROM','POS','REF','ALT','AC_ALT','AN','MAC','MAF','eligible_maf05','eligible_mac3']
    table(out/'variant_catalog.tsv',cat_fields,
          [[i+1,r['key'],r['sid'],r['locus'],r['chrom'],r['pos'],r['ref'],r['alt'],r['ac'],r['an'],r['mac'],r['maf'],int(r['maf']>=.05),int(r['mac']>=3)] for i,r in enumerate(records)])
    table(out/'genotype_qc.tsv',['variant_key','SNP_ID','min_DP','n_genotypes_DP_lt6','n_heterozygotes','n_heterozygotes_no_CATG_balance','n_heterozygotes_ALT_balance_outside_0.2_0.8'],
          [[r['key'],r['sid'],r['min_dp'],r['n_dp_lt6'],r['n_het'],r['n_het_no_balance'],r['n_het_ab_outside']] for r in records])
    afrows=[]
    for r in records:
        for site,inds in zip(SITES,groups):
            ac=sum(r['gt'][i] for i in inds);an=2*len(inds)
            afrows.append([r['key'],r['sid'],site,len(inds),an-ac,ac,an,ac/an])
    table(out/'allele_counts_by_site.tsv',['variant_key','SNP_ID','SITE','n_called','AC_REF','AC_ALT','AN','AF_ALT'],afrows)
    configs=[('master5385',lambda r:True),('main_maf05',lambda r:r['maf']>=.05),('sensitivity_mac3',lambda r:r['mac']>=3)]
    summary=[];commands=[]
    for name,keep in configs:
        rr=[r for r in records if keep(r)];dest=out/name;dest.mkdir()
        vv=dest/'variants.vcf'
        with vv.open('w') as f:
            f.write('\n'.join(headers)+'\n')
            for r in rr:f.write('\t'.join(r['fields'])+'\n')
        table(dest/'variants.tsv',['input_index','variant_key','SNP_ID','locus_id'],[[i+1,r['key'],r['sid'],r['locus']] for i,r in enumerate(rr)])
        table(dest/'genotypes_alt_dosage.tsv',['VCF_ID']+[r['sid'] for r in rr],[[s]+[r['gt'][i] for r in rr] for i,s in enumerate(samples)])
        with (dest/'baypass_counts.txt').open('w') as f:
            for r in rr:
                counts=[]
                for inds in groups:
                    ac=sum(r['gt'][i] for i in inds);counts.extend([2*len(inds)-ac,ac])
                f.write(' '.join(map(str,counts))+'\n')
        # No selection statistic is used for these reproducible fit candidates.
        byloc=defaultdict(list)
        for i,r in enumerate(rr):byloc[r['locus']].append((i+1,r))
        fits=[]
        for seed in (1101,1102,1103):
            for locus,items in byloc.items():
                i,r=min(items,key=lambda x:hashlib.sha256(f'{seed}:{x[1]["key"]}'.encode()).hexdigest())
                fits.append([seed,i,r['key'],r['sid'],locus])
        table(dest/'one_snp_per_locus_fit_candidates.tsv',['seed','input_index','variant_key','SNP_ID','locus_id'],fits)
        prefix=dest/'pcadapt'
        cmd=[str(args.plink2),'--vcf',str(vv),'--allow-extra-chr','--double-id','--make-bed','--out',str(prefix)]
        proc=subprocess.run(cmd,capture_output=True,text=True)
        (dest/'plink_conversion.stdout.txt').write_text(proc.stdout+proc.stderr)
        require(proc.returncode==0, f'PLINK conversion failed: {name}: {proc.stderr}')
        commands.append(cmd)
        mapping=verify_bed(prefix,rr,samples)
        table(dest/'pcadapt_variant_map.tsv',['bed_index','variant_key','SNP_ID','A1','A2'],mapping)
        summary.append(dict(dataset=name,n_individuals=len(samples),n_snps=len(rr),n_ipyrad_loci=len(byloc),bed_genotypes_verified=len(rr)*len(samples)))
    # Manifest created last; its absence indicates an incomplete preparation.
    inputs={str(p.relative_to(root)):sha(p) for p in (vcf,meta,fasta,Path(str(fasta)+'.fai'))}
    manifest=dict(status='validated_inputs_only',created_utc=datetime.now(timezone.utc).isoformat(),
                  assembly=ASSEMBLY,source_hashes=inputs,script_sha256=sha(__file__),
                  python=sys.version,plink2_version=version,commands=commands,datasets=summary,
                  genotype_filters='No additional genotype filters. DP/CATG diagnostics only.',
                  population_grouping='Nine sampling sites. Historical ZONE relabelled internally as SECTOR. POP_ASIG not used.',
                  fit_candidates='One SNP per locus by seeded SHA256 rank; NOT LD-pruned, NOT assumed neutral; no candidate statistics used.',
                  analysis_status='No outlier detection or significance testing performed.',
                  output_hashes={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file()})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--plink2',required=True,type=Path)
    build(p.parse_args())
