Sharp spectral geometric mean bounds for the problem of Abed, Nikolaeva and Novikov
Haobo Ma and Wenlin Zhang, 20 December 2026. CC BY 4.0.

Run tectonic note.tex with Tectonic 0.17.0 or run pdflatex note.tex twice.
The bibliography is included. For the optional computations use Python 3.9,
python3 -m pip install -r requirements.txt and python3 verify.py.
The printed JSON reproduces checks.json.

Theorem 1 has a formal counterpart for the qubit envelope at
https://github.com/the-omega-institute/trureturing/blob/02853c0a382e45e85e63d494e6b9d6766291c528/D5/S3/Quantum/Matrix/AbedNikolaevaNovikovItemSix.lean
The fixed-density, strictness, singular, higher-dimensional, block,
finite-algebra and threshold statements are proved in the text.

SymPy expands eight polynomial identities from Sections 2, 4 and 5.
At 100 decimal digits mpmath evaluates the original matrix square roots
for the qubit family with epsilon 10^(-7) at six contrasts, for the
three-dimensional family at k = 2,4,9,19,99 and N = 10,100,1000,10000,
and for the equal-contrast family with d = 0.0001 at density contrasts
0.87,0.90,0.95,0.99 and offsets -0.001,0,0.001 from the threshold.
The decimal tests illustrate the limits and signs. They use rounded
arithmetic and supply no universal error bound.
