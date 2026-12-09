# Treeline

Losslessly compressing biobank-scale genetic variation datasets can greatly expedite genetics research. However, compression algorithms can demand high memory requirements and subsequent compute costs. 

Treeline is a compression algorithm designed in 2026 to compress biobank-scale genetic variation datasets with minimal memory requirements, enabling more efficient compression and downstream analyses for research groups. 

This memory requirement is theoretically bounded (specifically O(n) on genetic variation datasets with n samples and m variants) and practically realized on real datasets, where Treeline compresses the August 2026-released All of Us v9 chromosome 1 (n = 1,071,324 haplotypes, m = 82,541,370 variants) .vcf.gz from 354.7 to 9.1 GB with a peak RAM usage of 0.48 GB/CPU. As a reference, playing the video game Among Us minimally requires 1 GB/CPU ("Among Us Compatibility Requirements", Innersloth 2022).

Treeline's compressed output maintains matrix-vector multiplication operability, similar to existing algorithms. As a result, users can perform downstream statistical analyses directly on Treeline's compressed representations without decompression.

Our full work is detailed in preprint, and our author list is Daniel W. Feng, Jae Young Baik, Amber Shen, and Luke O’Connor from the Department of Biomedical Informatics at Harvard Medical School.

This README provides an overview of how to use Treeline, a reproducable example with real data, and software details. Contact danielfeng@g.harvard.edu for queries.

## Dependencies

The core Treeline algorithm is written in C++20; Treeline profiles its own Resident Set Size RAM usage over runtime with wrapper scripts written in Python 3. Treeline's dependencies are C++20, Python 3, bcftools, h5py, and numpy.

## Sample data and example of using Treeline

Enclosed within this repository is an example dataset from the [publically-accesible](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/.) 1000 Genomes Project Consortium. Specifically, we have enclosed a subset of the chromosome 1 .vcf.gz and corresponding .tbi index over genomic variants in chr1:199000000-chr1:200000000. This dataset is trivially small, but it is a subset of the actual data (chr1:190000000-chr1:200000000) used to determine optimal Treeline hyperparameters on 1000 Genomes dataset benchmarking.

The commands below clone this repository, compress this sample data into a GRG (DeHaas D, Pan Z, Wei X., Enabling efficient analysis of biobank-scale data with genotype representation graphs., Nat. Comput. Sci. 2025) represented as binaries, and convert these binaries into to a final .h5 file. Compression on this sample dataset should require roughly 10 to 20 seconds.

```
git clone https://github.com/dfeng314/Treeline.git

python Treeline/incodevert.py --in-vcf Treeline/sample-data/1KG-chr1-199-200M.vcf.gz --outdir encoded -k 1500 -alpha 10
python Treeline/outconvert.py --indir encoded --outdir outconverted
```

## Comprehensive overview of adjacent provided scripts

#### Inconvert

#### Encode

#### Reduce

#### Outconvert

#### Verify

<img width="977" height="998" alt="image" src="https://github.com/user-attachments/assets/ca840826-2a5e-4be5-9f46-0afd671df5cb" />
