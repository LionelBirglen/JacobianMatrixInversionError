# Jacobian Matrix Inversion Error

Various Matlab, Julia, Python, and C++ scripts measuring the errors introduced when computing the inverse of the Jacobian matrix of a linkages using three methods: standard numerical package inverse function, singular value decomposition, and analytical wrench/twist inverse.<br>
<br>
Used software packages:<br>
- Matlab R2024b (https://www.mathworks.com/products/matlab.html)
- Julia 1.11.2 (https://julialang.org/downloads/) with libraries IJulia v1.26.0 and Plots v1.40.9 (plot library is optional)
- Python 3.12.1 (https://www.python.org/downloads/) with libraries NumPy v2.2.6 and Matplotlib v3.10.3 (plot library is optional)
- Arduino 1.8.19 (https://www.arduino.cc/en/software/) with library Eigen 0.3.2<br>
<br>
Matlab/Julia/Python reported results (see comments in files) on Win10 64-bit v22H2 with Intel i7-6700K CPU.<br>
C++ reported results (idem) with a SeeedStudio XIAO series ESP32-C3 using the Espressif driver v3.3.2. Expressif RISC-V GNU C++ compiler version is 14.2.0.<br>
<br>
This constitutes the supplementary material referred in the following reference:<br>
J. Massin and L. Birglen, "On Solving the Differential Direct Kinematics of Planar, Spherical, Orientational, and Translational Linkages," in IEEE Transactions on Robotics, vol. 42, pp. 1714-1728, 2026, doi: 10.1109/TRO.2026.3677061.<br>
https://ieeexplore.ieee.org/abstract/document/11457471
