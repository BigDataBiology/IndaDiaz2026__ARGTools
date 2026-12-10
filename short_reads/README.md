# Short-read ARG detection

Runs four ARG detection tools directly on metagenomic short reads (rather
than on the GMGC10 gene catalog, as in the rest of this repository):

| Tool    | Version                                  | Invocation                      |
|---------|------------------------------------------|---------------------------------|
| fARGene | [indajuan/fargene@3be196d][fargene]      | `fargene --meta`, one run per HMM model (22 models) |
| RGI     | 6.0.3, CARD 4.0.0                        | `rgi bwt --local`               |
| DeepARG | [deeparg-modern v2.0.0][deeparg] (DeepARG v2 bundle) | `deeparg short_reads_pipeline` |
| ResFinder | 4.6.0, resfinder_db 2.4.0 (KMA on reads) | `python -m resfinder --acquired -l 0.6 -t 0.8` |

[fargene]: https://github.com/indajuan/fargene
[deeparg]: https://github.com/gaarangoa/deeparg

The pipeline is a [jug](https://jug.readthedocs.io/) script and every tool
lives in its own [pixi](https://pixi.sh) environment.

## Files

- `jugfile.py` — the pipeline. All settings (input/output directories,
  threads, scratch location, CARD version, fARGene models) are at the top.
- `preprocess.ngl` — [NGLess](https://ngless.readthedocs.io/) script that
  quality-trims a sample's reads (`substrim`, min. quality 25, discard reads
  shorter than 45 bp; singletons are dropped).
- `download_deeparg_db.py` — downloads the DeepARG model/database bundle from
  Hugging Face. Run automatically by the pipeline; can also be run by hand.
- `pixi.toml` / `pixi.lock` — environments `fargene`, `rgi`, `deeparg`,
  `resfinder`, `ngless`, and `jug` (the last one runs the pipeline itself).

## Input

Samples use the classic NGLess layout, relative to this directory:

```
data/samples.txt                       # one sample name per line
data/metagenomes/<sample>/*.1.fq.gz    # paired-end reads, as understood by
data/metagenomes/<sample>/*.2.fq.gz    # ngless' load_fastq_directory
```

Only paired-end samples are supported.

## Running

```bash
pixi install
pixi run jug-status     # what is done / pending
pixi run jug-execute    # run everything (can be started several times in parallel)
```

Pixi tasks always run from this directory, which matters because
`jugfile.py` resolves `data/samples.txt` (and the other settings' paths)
relative to the working directory. If you call `jug` directly, `cd` here first.

The first run also builds the prerequisites, once:

- **CARD localDB** in `rgi_db/` (downloaded from card.mcmaster.ca, or built
  from a local `card.json` if `CARD_JSON` is set);
- **DeepARG bundle** in `deeparg_hf/`. To stage it ahead of time (e.g. on a
  login node with internet access), run
  `pixi run download-deeparg-db deeparg_hf`;
- **resfinder_db** in `resfinder_db/`, cloned from bitbucket at tag
  `RESFINDER_DB_VERSION` (2.4.0, the version used for GMGC10) and indexed with
  `kma index`. Only acquired genes are searched, so PointFinder/DisinFinder
  databases are not needed.

`jug-execute` uses `--keep-going`, so a failing sample does not stop the
others; failed tasks are retried on the next run.

## How each task runs

For every (sample, tool) pair, `jugfile.py`:

1. creates a scratch directory under `TMPDIR` (default: the system temporary
   directory; point it at node-local scratch on a cluster);
2. runs `preprocess.ngl` to write the trimmed reads there;
3. runs the tool with the scratch directory as working directory;
4. deletes everything in the tool's `out/` directory except the files listed
   in `KEEP` (see below), gzips what is left, copies it atomically to
   `output/<sample>/<tool>/`, and deletes the scratch directory.

Thus, reads are preprocessed separately for each tool (fARGene needs
uncompressed FastQ, the others get gzipped files), and tool intermediates
never reach the output tree.

## Output

Only these files are kept (all gzipped; the list is `KEEP` in `jugfile.py`):

```
output/<sample>/rgi/sample.bwt.gene_mapping_data.txt.gz
output/<sample>/rgi/sample.bwt.allele_mapping_data.txt.gz

output/<sample>/deeparg/sample.clean.deeparg.align.daa.tsv.gz
output/<sample>/deeparg/sample.clean.deeparg.mapping.ARG.gz
output/<sample>/deeparg/sample.clean.deeparg.mapping.ARG.merged.gz
output/<sample>/deeparg/sample.clean.deeparg.mapping.ARG.merged.quant.gz

output/<sample>/resfinder/ResFinder_results_tab.txt.gz        # hits, one per line
output/<sample>/resfinder/ResFinder_results_table.txt.gz      # hits, by drug class
output/<sample>/resfinder/ResFinder_Hit_in_genome_seq.fsa.gz  # consensus of the reads over each hit
output/<sample>/resfinder/sample.json.gz                      # all of the above, plus per-hit depth
output/<sample>/resfinder/resfinder_kma/kma_<class>.res.gz    # KMA's unfiltered per-template results

# fARGene, one directory per model (<class> is a key of FARGENE_MODELS)
# reconstructed genes:
output/<sample>/fargene/<class>/predictedGenes/predicted-orfs.fasta.gz
# reads passing the HMM (<basename> is preproc.pair.):
output/<sample>/fargene/<class>/retrievedFragments/<basename>_{1,2}_retrieved.fastq.gz
output/<sample>/fargene/<class>/retrievedFragments/trimmedReads/<basename>_1_retrieved_val_1.fq.gz
output/<sample>/fargene/<class>/retrievedFragments/trimmedReads/<basename>_2_retrieved_val_2.fq.gz
output/<sample>/fargene/<class>/retrievedFragments/all_retrieved_{1,2}.fastq.gz
```

A file (or directory) that a tool did not produce is simply missing, e.g.
`predictedGenes/` for a model where fARGene reconstructed no genes.

`output/`, `rgi_db/`, `deeparg_hf/`, `resfinder_db/`, and `jugfile.jugdata/`
are gitignored.

## Caveats

- Only settings passed to the tasks as arguments (directories, `CARD_JSON`,
  `CARD_VERSION`, `RESFINDER_DB_VERSION`, `RESFINDER_MIN_COV`,
  `RESFINDER_THRESHOLD`) are part of jug's task hashes. After changing `THREADS`,
  `TMPDIR`, or `FARGENE_MODELS`, results are **not** recomputed automatically;
  use `jug invalidate` if needed.
- `prepare_rgi_db`, `prepare_deeparg_db`, and `prepare_resfinder_db` skip the
  work if their target directory already looks complete (`rgi_db/localDB/`
  exists, or `deeparg_hf/.download-complete` or
  `resfinder_db/.install-complete` exists). Delete the directory to force a
  rebuild (e.g. after changing `CARD_VERSION` or `RESFINDER_DB_VERSION`).
- `kma index` exits with a non-zero status (17) even when it succeeds, so
  `prepare_resfinder_db` ignores its exit status and checks for the index
  files instead.


# Output

## RGI (allele table, all columns):

`awk -F'\t' -v OFS='\t' 'BEGIN{ while(("find . -mindepth 3 -maxdepth 3 -path \"./*/rgi/sample.bwt.allele_mapping_data.txt.gz\" 2>/dev/null" | getline f)>0){ split(f,p,"/"); s=p[2]; cmd="gzip -dc \"" f "\""; nr=0; while((cmd | getline line)>0){ nr++; n=split(line,a,"\t"); if(nr==1){ k=0; for(i=1;i<=n;i++){ keep[++k]=i; h[k]=a[i] } if(!hdr){ printf "sample\ttool"; for(j=1;j<=k;j++) printf "\t%s",h[j]; printf "\n"; hdr=1 } continue } printf "%s\trgi",s; for(j=1;j<=k;j++) printf "\t%s",a[keep[j]]; printf "\n" } close(cmd) } }' > rgi_allele_all.tsv`

`awk -F'\t' -v OFS='\t' 'BEGIN{ while(("find . -mindepth 3 -maxdepth 3 -path \"./*/rgi/sample.bwt.gene_mapping_data.txt.gz\" 2>/dev/null" | getline f)>0){ split(f,p,"/"); s=p[2]; cmd="gzip -dc \"" f "\""; nr=0; while((cmd | getline line)>0){ nr++; n=split(line,a,"\t"); if(nr==1){ k=0; for(i=1;i<=n;i++){ keep[++k]=i; h[k]=a[i] } if(!hdr){ printf "sample\ttool"; for(j=1;j<=k;j++) printf "\t%s",h[j]; printf "\n"; hdr=1 } continue } printf "%s\trgi",s; for(j=1;j<=k;j++) printf "\t%s",a[keep[j]]; printf "\n" } close(cmd) } }' > rgi_gene_all.tsv`

## ResFinder (json output to tsv):

`ls */resfinder/sample.json.gz > json_list.txt
python3 resfinder_json_to_tsv.py resfinder_hits.tsv.gz @json_list.txt`

## DeepARG (merged.quant, no header in the file, so the column names are my inference):

`awk -F'\t' -v OFS='\t' 'BEGIN{ print "sample","tool","gene","class","reads","covered_aa","gene_length_aa","covered_fraction"; while(("find . -mindepth 3 -maxdepth 3 -path \"./*/deeparg/*.mapping.ARG.merged.quant.gz\" 2>/dev/null" | getline f)>0){ split(f,p,"/"); cmd="gzip -dc \"" f "\""; while((cmd | getline line)>0){ split(line,a,"\t"); print p[2],"deeparg",a[1],a[2],a[3],a[4],a[5],a[6] } close(cmd) } }' > deeparg_all.tsv`

`awk -F'\t' -v OFS='\t' 'BEGIN{ print "sample","tool","gene","class","reads","aligned_aa","best_hit","hit_gene","identity"; while(("find . -mindepth 3 -maxdepth 3 -path \"./*/deeparg/*.mapping.ARG.gz\" 2>/dev/null" | getline f)>0){ split(f,p,"/"); cmd="gzip -dc \"" f "\""; delete cnt; delete aln; delete cls; delete idw; while((cmd | getline line)>0){ if(line ~ /^#/ || line == "") continue; k=split(line,a,"\t"); if(k<12) continue; key=toupper(a[1]) "\t" a[6]; cnt[key]+=a[12]; aln[key]+=a[9]; cls[key]=a[5]; idw[key]+=a[8]*a[12] } close(cmd); for(key in cnt){ split(key,b,"\t"); split(b[2],h,"|"); print p[2],"deeparg",b[1],cls[key],cnt[key],aln[key],b[2],toupper(h[3]),idw[key]/cnt[key] } } }' > deeparg_map_all.tsv`


## fARGene (reads in all_retrieved_1 and _2 per model folder and ORF, NA if unreadable):

`mkdir -p fg_parts; for m in $(find . -mindepth 3 -maxdepth 3 -type d -path "./*/fargene/*" | awk -F/ '{print $4}' | sort -u); do awk -F'\t' -v OFS='\t' -v m="$m" 'BEGIN{ while(("find . -mindepth 3 -maxdepth 3 -type d -path \"./*/fargene/" m "\" 2>/dev/null" | getline d)>0){ split(d,p,"/"); for(r=1;r<=2;r++){ f=d "/retrievedFragments/all_retrieved_" r ".fastq.gz"; n="NA"; if(system("test -r \"" f "\"")==0){ cmd="gzip -dc \"" f "\" 2>/dev/null | wc -l"; if((cmd | getline x)>0) n=x/4; close(cmd) } c[r]=n } print p[2],"fargene",p[4],c[1],c[2] } }' > fg_parts/$m.tsv & done; wait; { printf 'sample\ttool\tmodel\treads_R1\treads_R2\n'; cat fg_parts/*.tsv; } > fargene_all.tsv; wc -l fargene_all.tsv`


`find . -path '*/fargene/*/predictedGenes/predicted-orfs.fasta.gz' | while read -r f; do gzip -dc "$f" | awk -v p="$(echo "$f" | awk -F/ '{print $(NF-4) "@@@" $(NF-2) "@@@"}')" '/^>/ {print ">" p substr($0,2); next} {print}'; done > fargene.fasta`

`{ printf 'sample\tclass\tn_orfs\n'; grep '^>' fargene.fasta | awk -F'@@@' '{ n[substr($1,2) "\t" $2]++ } END { for (k in n) print k "\t" n[k] }' | sort -k1,1 -k2,2; } > fargene_orfs.tsv`

`diamond makedb --in fargene_hits.faa -d unigene_db && diamond blastx -q /work/microbiome/users/luispedro/work/IndaDiaz2026__ARGTools/short_reads/output/fargene.fasta -d unigene_db -e 1e-5 -k 1 -p 8 -f 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp -o fargene_orfs_from_short_reads_vs_unigenes.tsv`


