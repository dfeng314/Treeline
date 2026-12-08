# Treeline

Treeline is an algorithm to compression biobank-scale genetic variation datasets, such as those observed in All of Us, with negligible memory overhead.
The algorithm itself is detailed in its corresponding publication and supplementary information; this README discusses how to run Treeline in practice and some implementation details.

Authors...



## Example of use with sample data

'''
git clone https://github.com/dfeng314/Treeline.git
python Treeline/incodevert.py --in-vcf Treeline/sample-data/1KG-chr1-199-200M.vcf.gz --outdir encoded -k 1500 -alpha 10
python Treeline/outconvert.py --indir encoded --outdir outconverted
'''

## Comprehensive overview of adjacent provided scripts

#### Inconvert

#### Encode

#### Reduce

#### Outconvert

#### Verify

<img width="977" height="998" alt="image" src="https://github.com/user-attachments/assets/ca840826-2a5e-4be5-9f46-0afd671df5cb" />
