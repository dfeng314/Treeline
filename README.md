# Treeline

Losslessly compressing biobank-scale genetic variation datasets can greatly expedite genetics research. However, compression algorithms can demand high memory requirements and subsequent compute costs. 

Treeline is a compression algorithm that we designed in 2026 to compress biobank-scale genetic variation datasets with minimal memory requirements, enabling more efficient compression and downstream analyses for research groups. This memory requirement is theoretically guaranteed (specifically, O(n) on genetic variation datasets with n samples and m variants) and practically realized on real datasets, where Treeline compresses the August 2026-released National Institutes of Health All of Us v9 chromosome 1 (n = 1,071,324 haplotypes, m = 82,541,370 variants) .vcf.gz from 354.7 to 9.1 GB with a peak RAM usage of 0.48 GB/CPU. As a reference, the minimal RAM requirement to play the pandemic-hit video game Among Us is 1 GB/CPU (Innersloth, Among Us Compatibility Requirements, 2022). Like many existing compression algorithms, Treeline's output maintains matrix-vector multiplication operability, so users can perform downstream statistical analyses directly on Treeline's compressed representations without decompression.

Our full work is detailed in preprint, and our author list is Daniel W. Feng, Jae Young Baik, Amber Shen, and Luke O’Connor from the Department of Biomedical Informatics at Harvard Medical School. Contact danielfeng@g.harvard.edu for queries. This README provides an overview of how to use Treeline, a reproducable example with real data, and software details.

## Dependencies

The core Treeline algorithms are written in C++20; Treeline profiles its own Resident Set Size RAM usage over runtime with Python 3 and bash wrapper scripts.


## Example of use with sample data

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
