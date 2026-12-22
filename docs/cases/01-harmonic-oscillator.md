# 01 · Harmonic oscillator

[All projects](../README.md) · [Campaign design](../workflow-and-campaigns.md) · [Suite support](../suite.md) · [Next](02-coupled-chain.md)

**How accurately can you measure a period when the integrator changes the orbit?** Fit the dependence of the period on both mass and stiffness. Then examine a method that gets the early oscillations nearly right while steadily adding energy.

## Model

A mass $m>0$ moves along a line with displacement $q$ from the equilibrium position of a spring of stiffness $k>0$. With no damping or driving,

$$
\dot q=v,\qquad \dot v=-\omega^2 q,\qquad \omega=\sqrt{k/m},\qquad E=(mv^2+kq^2)/2.
$$

Start at $q(0)=A$, $v(0)=0$. The exact trajectory is $q=A\cos(\omega t)$ and $v=-A\omega\sin(\omega t)$. A first dimensionless example uses $m=k=1$, $A=0.1$, spring rest length 1 and a rigid anchor at the origin. The actual mass position is the rest length plus $q$. Keep the mass on one side of the anchor throughout the radial-spring experiment. The [spring network](https://github.com/dingyisun0101/staged-physics/blob/90703681de200e04fce7d039f77a79d0194b061f/docs/MODEL.md) excludes nearly coincident endpoints.

## Planned studies

1. **Phase portrait.** Compare forward Euler and velocity-first symplectic Euler. Both set $v_{n+1}=v_n-h\omega^2q_n$. Forward Euler uses $q_{n+1}=q_n+hv_n$. Symplectic Euler uses $v_{n+1}$ in the position update. Try $h=0.05,0.025,0.0125$ to $t=20$. Plot both trajectories against the exact ellipse.
2. **Period law.** Vary $m$ and $k$ independently. Interpolate successive zero crossings in the same direction and estimate the period over multiple cycles. Fit $P/P_0=C(m/m_0)^p(k/k_0)^s$ with free slopes. Test $p=1/2$ and $s=-1/2$. Keep $h\omega$ controlled and repeat the fits at smaller steps.
3. **Accuracy and stability.** Fit the convergence order of the joint position and velocity error at fixed physical time. Scale velocity by $1/\omega$ before combining errors. Also report phase drift and the range of $E/E_0$. For the stability scan use the linear displacement equations directly so the anchor cannot interfere.

## Checks and publication

Forward Euler gives $E_{n+1}/E_n=1+(h\omega)^2$ exactly in real arithmetic. The symplectic update matrix has determinant one and trace $2-(h\omega)^2$. Its oscillatory stability interval is $0<h\omega<2$. Test both sides of the boundary over a bounded number of steps. Both schemes are first order in the state at fixed time. A period estimate may converge differently.

Publish a phase portrait beside the energy histories, a stability map, a table of errors and the period-law estimates with refinement sensitivity. See [Hamiltonian time integration](https://www.phys.ksu.edu/personal/gahs/phys707-prog/Class6.pdf#page=5) for the numerical background.
