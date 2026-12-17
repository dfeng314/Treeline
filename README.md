# Treeline

Losslessly compressing biobank-scale genetic variation datasets can greatly expedite genetics research. However, compression algorithms can demand high memory requirements and subsequent compute costs. 

Treeline is a biobank-scale dataset compression algorithm that we developed in 2026 with minimal memory requirements, enabling more efficient compression and downstream analyses for research groups. 

This memory requirement is theoretically bounded (specifically O(n) on genetic variation datasets with n samples and m variants) and practically realized on modern datasets, where Treeline compresses the August 2026-released All of Us v9 chromosome 1 (n = 1,071,324 haplotypes, m = 82,541,370 variants) .vcf.gz from 354.7 to 9.1 GB with a peak RAM of 0.48 GB/CPU. This is generally lower than the baseline offerings of most modern compute providers and, for tangible reference, allows Treeline to compress biobank-scale datasets unparallelized in roughly half the RAM requirement of Among Us (1 GB, Among Us Compatibility Requirements, Innersloth 2022).

Treeline's compressed output maintains matrix-vector multiplication operability, similar to existing algorithms. Users can perform downstream statistical analyses directly on Treeline's compressed .h5 representations without decompression using existing infrastructure detailed in (Highly efficient genotype compression leveraging genealogical relatedness, A Shen, X Wang, N Mancuso, LJ O'Connor, 2026).

Our full work, algorithmic details, references, and acknowledgements are detailed in preprint. Our author list is Daniel W. Feng, Jae Young Baik, Amber Shen, and Luke O’Connor from the Department of Biomedical Informatics at Harvard Medical School.

This README provides an overview of how to use Treeline, a reproducable example with real data, and software details. Contact danielfeng@g.harvard.edu for queries.

## Dependencies

Treeline uses Python 3, NumPy, h5py, bcftools, and HTSlib. Building from source requires a C++20 compiler. The bundled executables target Linux x86-64.

### macOS on Apple Silicon

Use an Apple Silicon (arm64) installation of Conda and the Xcode Command Line Tools (run `xcode-select --install` if needed). From a directory whose full path contains no spaces, run the following commands to build native executables and compress the bundled 1000 Genomes sample.

```bash
conda create -n treeline --override-channels -c conda-forge -c bioconda python=3.12 numpy h5py bcftools htslib
conda activate treeline
git clone https://github.com/dfeng314/Treeline.git
(cd Treeline/process && bash compile-commands.txt)
python Treeline/incodevert.py --in-vcf Treeline/sample-data/1KG-chr1-199-200M.vcf.gz --outdir encoded -k 1500 -alpha 10 -profileInterval 0
python Treeline/outconvert.py --indir encoded --outdir outconverted -profileInterval 0
python -c 'import h5py; f = h5py.File("outconverted/out-h5.h5", "r"); print(len(f["mappings"]), "mappings")'
```

The last command should print `23654 mappings`. Keep `-profileInterval 0` on both commands and on other Treeline scripts when running on macOS. The default memory profiler reads Linux's `/proc` filesystem.

## Sample data and minimal example of using Treeline

Enclosed within this repository is an example dataset from the [publically-accesible](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/.) 1000 Genomes Project Consortium. Specifically, we have enclosed a subset of the chromosome 1 .vcf.gz and corresponding .tbi index over genomic variants in chr1:199000000-chr1:200000000. This dataset is trivially small, but it is a subset of the actual data (chr1:190000000-chr1:200000000) used to determine optimal Treeline hyperparameters on 1000 Genomes dataset benchmarking.

### Linux x86-64

The 3 commands below:

1. Clone Treeline,
2. Compress this sample data into a Genotype Representation Graph (GRG) data structure (Enabling efficient analysis of biobank-scale data with genotype representation graphs, D DeHaas, Z Pan, X Wei, 2025) represented as binaries, and
3. Convert these binaries into to a final .h5 file.

Compression on this sample dataset with the above commands requires roughly 10 to 20 seconds.

```
git clone https://github.com/dfeng314/Treeline.git
python Treeline/incodevert.py --in-vcf Treeline/sample-data/1KG-chr1-199-200M.vcf.gz --outdir encoded -k 1500 -alpha 10
python Treeline/outconvert.py --indir encoded --outdir outconverted
```

Treeline's core algorithms have already been compiled into executables. If these executables are failing due to dependency issues, they can be recompiled within a conda environment with HTSlib installed. From the directory containing the clone, run:

```
(cd Treeline/process && bash compile-commands.txt)
```

## Additional functionality and scripts

The above commands comprise the minimal commands needed to compress a dataset, but we provide additional functionality that allows for verifying compression or obtaining intermediates. This has been summarized in a flowchart below; each box downstream of the sample data – which can be supplemented by the desired .vcf.gz to compress – represents an intermediate or output directory with Treeline. All such directories include memory profiling and real-time progress logging by default. This flowchart includes the respective operations/commands to move from one intermediate to the next, and the sample commands above are present in bold on the right side. We detail all operations below; hyperparameters and additional options for each can be viewed with the -h flag on the associated Python script. 

<img width="977" height="998" alt="image" src="https://github.com/user-attachments/assets/ca840826-2a5e-4be5-9f46-0afd671df5cb" />

#### Inconvert

Inconvert is an intermediate script that reads a .vcf.gz and writes out, for each variant, solely carrier indices. This is algorithmically trivial and prevents Treeline from having to read in many uninformative non-carrier indices during compression.

#### Encode

Encode performs the core Treeline compression algorithm. Hyperparameters -k and -alpha match those detailed in our preprint.

#### Incodevert

During development, our initial intention of dividing "inconvert" and "encode" into two operations was the following: if compression (encode) requires extensive memory resources, we should minimize the runtime spent in this step by pre-processing all input (inconvert) first. This preprocessing requires virtually no memory, so, while separating these two steps accrues additional runtime overhead by re -writing and -reading carrier indices, the runtime spent in preprocessing may require a much lower compute cost to the point that it outweighs this overhead.

However, upon benchmarking the Treeline algorithm, we found that its memory usage is sufficiently low on real biobank-scale datasets to the point that there is no practical cheaper compute tier for preprocessing, anyways. Therefore, we provide "incodevert," which optionally skips this intermediate carrier-only representation and its associated runtime overhead. We recommend this for most users unless they plan to compress a dataset with roughly an order of magnitude more haplotypes than that of All of Us v9, at which point the initial intention of separating "inconvert" and "encode" may become relevant.

#### Reduce

Reduce is an optional operation that takes Treeline output and removes nodes with low in/out degree from its underlying graph representation. This maintains an accurate representation and can speed up downstream matrix multiplication for dataset analysis.

#### Outconvert

Outconvert takes in Treeline binary ouputs and converts them to a single .h5 file. This script is relatively trivial; while all other operations rely on C++20 executables, outconvert is directly implemented in Python alone via h5py and effectively outright pipes binaries to .h5s. 

#### Verify

Verify takes in a) inconverted carrier indices and b) Treeline's compressed output, checking that the resulting compression is indeed a faithful, lossless representation. The resulting directory has no output excluding profiling files and a log either detailing successful verification or the first compressed variant carrier set that deviates from input. This can be checked by first running Treeline, second artificially editting Treeline's input at a known location, and third determining that verification correctly identifies this altered location. 

