# hyperspace-xtid :milky_way:
<i>An all-in-one toolbox for spacer design and analysis.</i>

XTID implementation of the original [hyperspace analysis pipeline](https://github.com/stxcode/hyperspace).
Forked from v1.7.
---
## Brief Descriptions of Initial Modifications:

Note that because of Docker removal, this essentially must be run on Beagle.

- Updated reference genomes to hg38, T2T-MFA8v1.1, and mm39.
- Additional genomes can be more easily implemented by directly downloading .fa/.gff files. 
- Faster checking of conservation and off-target analysis through parallelization.
- Additional off-target checking for truncated guide sequences.
- Guide secondary structure analysis.
- 18-22mer sequence variants + 5th nucleotide PAM annotation.
- Modified promoter search configuration for on-target and off-target.
- Removal of docker implementation as led to frequent troubleshooting.
- Removal of unused columns such as off-target and sequencing filtering.

All datasets used for analysis are currently hosted on Hornet:
`/mnt/hornet/data/analysis/XTID/datasets/hyperspace_datasets`
