# One spatial pattern, three experiments

[Project guide](README.md) · [Chain](cases/02-coupled-chain.md) · [Heat](cases/03-heat-equation.md) · [Quantum wave](cases/04-quantum-tunneling.md)

Pick a sinusoidal pattern on a ring. In a chain it measures displacement. In a conductor it measures temperature contrast. For a quantum particle it gives the spatial dependence of a complex wavefunction. How much of the original mode remains after a time $t$?

![Exact modal responses in each system's dimensionless time](figures/ring-modes.svg)

*Analytical predictions.* The horizontal axes and the labels around the circle give each system's own dimensionless time $\tau$, from zero to $2\pi$. Dots mark quarter turns. The first two panels show the signed amplitude relative to its initial value. The third plots the real and imaginary parts of the normalized complex amplitude.

## Build the reference

Take an even number $N$ of equally spaced sites on a ring of circumference $L$ and write $a=L/N$. Define the positive semidefinite difference operator

$$
(Ku)_n = \frac{2u_n-u_{n-1}-u_{n+1}}{a^2}
$$

with indices understood modulo $N$. A Fourier mode $u_n=\exp(2\pi i jn/N)$ acquires factors $\exp(\pm 2\pi i j/N)$ at the two neighboring sites. Substitution gives

$$
K u = \lambda_j u, \qquad \lambda_j=\frac{4}{a^2}\sin^2\left(\frac{\pi j}{N}\right).
$$

For real fields use the cosine part. For a quantum state normalize with $a\sum_n |\psi_n|^2=1$. A useful first comparison is $N=32$, $L=2\pi$ and $j=2$ in dimensionless units. See [Gilbert Strang's lecture on circulant matrices](https://ocw.mit.edu/courses/18-065-matrix-methods-in-data-analysis-signal-processing-and-machine-learning-spring-2018/resources/lecture-31-eigenvectors-of-circulant-matrices-fourier-matrix/index.html).

## Predict the time dependence

| System | Evolution on the grid | Dimensionless time | Relative amplitude |
| --- | --- | --- | --- |
| Unit-mass chain, initially at rest | $\ddot q=-c^2 Kq$ | $\tau=c\sqrt{\lambda_j}\,t$ | $\cos\tau$ |
| Heat with diffusivity $D$ | $\dot T=-D K T$ | $\tau=D\lambda_j t$ | $e^{-\tau}$ |
| Free quantum particle | $i\hbar\dot\psi=\hbar^2 K\psi/(2m)$ | $\tau=\hbar\lambda_j t/(2m)$ | $e^{-i\tau}$ |

For a field $f$, measure the complex ratio $\langle u,f(t)\rangle/\langle u,f(0)\rangle$ with the Hermitian inner product, provided the initial projection is nonzero. For the chain and heat examples use a real cosine with no sine component. A uniform temperature background drops out for $j\ne0$.

A single quantum eigenmode has constant probability density. Its phase checks the solver. To observe interference in the density, combine modes with **different eigenvalues**, such as $j=1$ and $j=2$. Opposite wave numbers alone have equal energies here.

## Diagnose an error

1. **Fix the grid and refine time.** Compare measured amplitudes with the functions above. This tests the time integrator at a fixed spatial resolution.
2. **Fix the circumference and mode number.** Increase $N$ while controlling time error. Compare $\lambda_j$ with $(2\pi j/L)^2$. This isolates spatial dispersion for a continuum model. For a physical chain at fixed lattice spacing the discrete dispersion is itself the physics.
3. **Check the zero mode.** Uniform displacement at rest, mean temperature and the free zero-momentum amplitude should remain constant.
4. **Check the shortest wavelength.** Alternating signs probe the most restrictive stability limit for explicit diffusion and the highest chain frequency.

Publish measured responses and residuals against these exact curves with the grid, time step and precision recorded. The figure above can be reconstructed directly from the three functions in the table.
