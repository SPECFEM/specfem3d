# Elastic domain - implementation details

This document details the mathematical formulation and implementation of gravity in elastic (solid) domains in SPECFEM3D Cartesian,
including the volume body force terms, the modified (non-symmetric) gravity stress tensor, and the free-surface condition under gravity.


For the companion formulation in acoustic (fluid) domains, see [README_acoustic_gravity_free_surface.md](README_acoustic_gravity_free_surface.md).


The equations and implementation follow the Cowling approximation, i.e., the perturbation of the gravitational potential
itself (self-gravitation) is neglected.



## Equations of Motion for Solid Domains

The equation of motion for an elastic medium with density $\rho$ under a gravitational acceleration $\mathbf{g}$,
simplified by Cowling's approximation, is given by Komatitsch & Tromp (2002), eq. (7):

$$ \rho \left( \partial_t^2 \mathbf{s} + 2 \boldsymbol{\Omega} \times \partial_t \mathbf{s} \right) = \nabla \cdot \mathbf{T} + \nabla (\rho \mathbf{s} \cdot \mathbf{g}) - \{ \nabla \cdot (\rho \mathbf{s}) \} \, \mathbf{g} + \mathbf{f} $$

where $\mathbf{s}$ is displacement, $\mathbf{T}$ the incremental Lagrangian Cauchy stress tensor, $\boldsymbol{\Omega}$ the Earth's angular rotation vector
and $\mathbf{f}$ an external force.
Ignoring the Earth's rotation effect (Coriolis force) and any external forces, the strong form for the elastic medium
in a gravity field becomes:

$$ \rho \partial_t^2 \mathbf{s} = \nabla \cdot \mathbf{T} + \underbrace{ \nabla (\rho \mathbf{s} \cdot \mathbf{g}) - \{ \nabla \cdot (\rho \mathbf{s}) \} \, \mathbf{g} }_{\text{gravity terms}} $$

As for the fluid formulation, we find two additional gravity (buoyancy) terms: a gradient term $\nabla (\rho \mathbf{s} \cdot \mathbf{g})$
and a divergence term $- \{ \nabla \cdot (\rho \mathbf{s}) \} \mathbf{g}$.


### Gravity stress tensor G

To rewrite the two gravity terms in a more compact form, following Komatitsch & Tromp (2002), we define a second-order tensor

$$ \mathbf{G} = \rho \left[ \mathbf{s} \mathbf{g} - (\mathbf{s} \cdot \mathbf{g}) \mathbf{I} \right] $$

which is **non-symmetric** (since $\mathbf{s} \mathbf{g} \neq (\mathbf{s} \mathbf{g})^T = \mathbf{g} \mathbf{s}$ in general).
It is useful to separate $\mathbf{G}$ into two distinct second-order tensors:

$$ \mathbf{G}_1 = \rho \, (\mathbf{s} \cdot \mathbf{g}) \mathbf{I} \qquad \text{(symmetric)} $$
$$ \mathbf{G}_2 = \rho \, \mathbf{s} \mathbf{g} \qquad \text{(non-symmetric)} $$

such that $\mathbf{G} = \mathbf{G}_2 - \mathbf{G}_1$.
Taking the divergence of each yields:

$$ \nabla \cdot \mathbf{G}_1 = \nabla \cdot \{ \rho (\mathbf{s} \cdot \mathbf{g}) \mathbf{I} \} = \nabla (\rho \mathbf{s} \cdot \mathbf{g}) $$

$$ \nabla \cdot \mathbf{G}_2 = \nabla \cdot \{ \rho \mathbf{s} \mathbf{g} \} = \{ \nabla \cdot (\rho \mathbf{s}) \} \mathbf{g} + (\rho \mathbf{s}) \cdot \nabla \mathbf{g} $$

Using $\{ \nabla \cdot (\rho \mathbf{s}) \} \mathbf{g} = \nabla \cdot \mathbf{G}_2 - (\rho \mathbf{s}) \cdot \nabla \mathbf{g}$
and the definition of the gradient of the gravitational acceleration

$$ \mathbf{H} = \nabla \mathbf{g} \qquad (H_{ij} = \partial_i g_j, \ \text{symmetric since } \mathbf{g} = - \nabla \Phi) $$

the elasto-gravity equations of motion can be written in terms of an effective total stress tensor:

$$ \rho \partial_t^2 \mathbf{s} = \nabla \cdot (\mathbf{T} - \mathbf{G}) + (\rho \mathbf{s}) \cdot \mathbf{H} $$

The effective stress tensor $\mathbf{T} - \mathbf{G}$ is non-symmetric since $\mathbf{G}$ is non-symmetric.


## Weak Form

Building the weak form of the equations of motion by dotting the strong form with an arbitrary test vector $\mathbf{w}$
and integrating by parts over the elastic domain $\Omega$ yields:

$$ \int_\Omega \mathbf{w} \cdot (\rho \partial_t^2 \mathbf{s}) d\Omega = \underbrace{ \int_\Omega \mathbf{w} \cdot (\nabla \cdot \mathbf{T}) d\Omega }_{\text{stress term}} + \underbrace{ \int_\Omega \mathbf{w} \cdot \nabla (\rho \mathbf{s} \cdot \mathbf{g}) d\Omega }_{\text{1. gravity term}} - \underbrace{ \int_\Omega \mathbf{w} \cdot \{ \nabla \cdot (\rho \mathbf{s}) \} \mathbf{g} \, d\Omega }_{\text{2. gravity term}} $$

We consider each right-hand side term separately.

##### Stress term

Using the divergence theorem on $\nabla \cdot (\mathbf{w} \cdot \mathbf{T}) = \mathbf{w} \cdot (\nabla \cdot \mathbf{T}) + \nabla \mathbf{w} : \mathbf{T}$ gives:

$$ \int_\Omega \mathbf{w} \cdot (\nabla \cdot \mathbf{T}) d\Omega = \int_{\partial \Omega} \mathbf{w} \cdot (\mathbf{T} \cdot \hat{\mathbf{n}}) d\Gamma - \int_\Omega \nabla \mathbf{w} : \mathbf{T} d\Omega $$

where $\hat{\mathbf{n}}$ is the outward unit normal. At the free surface, the stress-free condition sets the traction
$\mathbf{t} = \mathbf{T} \cdot \hat{\mathbf{n}}$ to zero and the surface integral cancels out.

##### 1. gravity term (gradient term)

Since $(\rho \mathbf{s} \cdot \mathbf{g})$ is a scalar field, using $\nabla \cdot \mathbf{w} = \nabla \mathbf{w} : \mathbf{I}$
and the definition of $\mathbf{G}_1 = \rho (\mathbf{s} \cdot \mathbf{g}) \mathbf{I}$:

$$ \int_\Omega \mathbf{w} \cdot \nabla (\rho \mathbf{s} \cdot \mathbf{g}) d\Omega = \int_{\partial \Omega} \left[ (\rho \mathbf{s} \cdot \mathbf{g}) \mathbf{w} \right] \cdot \hat{\mathbf{n}} \, d\Gamma - \int_\Omega \nabla \mathbf{w} : \mathbf{G}_1 d\Omega $$

##### 2. gravity term (divergence term)

Writing out the divergence of $(\mathbf{w} \cdot \mathbf{g}) (\rho \mathbf{s})$ and using the definition of
$\mathbf{G}_2 = \rho \, \mathbf{s} \mathbf{g}$ together with $\mathbf{H} = \nabla \mathbf{g}$:

$$ \int_\Omega \mathbf{w} \cdot \{ \nabla \cdot (\rho \mathbf{s}) \} \mathbf{g} \, d\Omega = \int_{\partial \Omega} (\mathbf{w} \cdot \mathbf{g}) (\rho \mathbf{s}) \cdot \hat{\mathbf{n}} \, d\Gamma - \int_\Omega \nabla \mathbf{w} : \mathbf{G}_2 d\Omega - \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega $$

The $\mathbf{H}$ term appears here when deriving the weak form from the (original) strong form.

##### Final weak form

Putting all terms together and combining the surface integrands.
The gravity surface terms combine to:

$ - \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}} \, d\Gamma = \int_{\partial \Omega} \left[  \left( \rho \mathbf{s} \cdot \mathbf{g} \right) \mathbf{w} - \left( \mathbf{w} \cdot \mathbf{g} \right) (\rho \mathbf{s}) \right] \cdot \hat{\mathbf{n}} \, d\Gamma = \int_{\partial \Omega} \left[ \mathbf{g} \times \left( \mathbf{w} \times (\rho \mathbf{s}) \right) \right] \cdot \hat{\mathbf{n}} \, d\Gamma $


In index notation, this can be written as:

$ - \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}} \, d\Gamma =  \int_{\partial \Omega} \left[ (\rho s_k g_k) w_i - (w_k g_k) (\rho s_i) \right] n_i \, d\Gamma = \int_{\partial \Omega} w_k \, \rho \left[ (\mathbf{s} \cdot \mathbf{g}) \delta_{ki} - g_k s_i \right] n_i \, d\Gamma $

> [!NOTE]
> If $\mathbf{g}$ and the surface normal $\hat{\mathbf{n}}$ are collinear, this gravity surface integral cancels out since $\mathbf{g} = \alpha \, \hat{\mathbf{n}}$ and the integrand $\left( \mathbf{g} \times \mathbf{a} \right) \cdot \hat{\mathbf{n}} = \alpha \left( \hat{\mathbf{n}} \times \mathbf{a} \right) \cdot \hat{\mathbf{n}} = 0$ vanishes.
>
> That is, if $\mathbf{g}$ points in direction of the surface normal $\hat{\mathbf{n}}$, the only surface term left in the weak form is the traction term $\int_{\partial \Omega} \mathbf{w} \cdot \mathbf{T} \cdot \hat{\mathbf{n}} \, d\Gamma$.


The volume term combines into $- \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} + \mathbf{G}_1 - \mathbf{G}_2 ) d\Omega$,
i.e., the effective (non-symmetric) stress tensor $\mathbf{T} - \mathbf{G}$.

This leads to the final weak form of the elasto-gravity equations of motion:

$$ \int_\Omega \mathbf{w} \cdot (\rho \partial_t^2 \mathbf{s}) d\Omega = - \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} - \mathbf{G} ) d\Omega + \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega + \int_{\partial \Omega} \mathbf{w} \cdot ( \mathbf{T} - \mathbf{G}^T ) \cdot \hat{\mathbf{n}} \, d\Gamma $$



## Quasi-hydrostatic approximation

Here we follow Dahlen & Tromp (1998, section 3.11) and assume that the Earth is in hydrostatic equilibrium
and neglect the non-hydrostatic pre-stress. This implies that equal surfaces of initial pressure, density and geopotential coincide.
Thus, it follows that $\mathbf{g}$ and $\nabla \rho$ are collinear, as well as $\mathbf{g}$ and $\nabla p$.
The quasi-hydrostatic approximation is a zeroth-order approximation assuming that the deviatoric pre-stress can be neglected.

> [!NOTE]
> SPECFEM3D Globe applies this quasi-hydrostatic approximation and also assumes that the effects of ellipticity and rotation on $\mathbf{g}$ and $\mathbf{H}$ can be neglected such that $\mathbf{g}$ always points in radial direction.
> SPECFEM3D Cartesian also applies this quasi-hydrostatic approach and assumes that $\mathbf{g}$ always points in vertical $\hat{\mathbf{z}}$ direction.

For a level surface, the gradient of the level quantity must be normal to the surface, i.e., the gradient of the geopotential $\mathbf{g} = -\nabla \Phi$ is parallel to the normal of the level surface.
In the hydrostatic approximation, the free surface is a level surface because it is precisely where the background hydrostatic pressure $p_0$​ vanishes (matching the near-zero pressure of the atmosphere above). As a consequence, it follows that $\mathbf{g} \| \hat{\mathbf{n}}$ on the free surface. The same collinearity of $\mathbf{g}$ and the surface normal $\hat{\mathbf{n}}$ holds for any internal discontinuity interface, like the Core-Mantle Boundary (CMB) and Inner-Core Boundary (ICB).

As seen above, the condition $\mathbf{g} \| \hat{\mathbf{n}}$ leads to the vanishing of the $\mathbf{G}$ surface term $ - \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}} \, d\Gamma$ and the only surface term left in the weak form is $\int_{\partial \Omega} \mathbf{w} \cdot \mathbf{T} \cdot \hat{\mathbf{n}} \, d\Gamma$. We thus obtain the final weak form of the elasto-gravity equations of motion under a **quasi-hydrostatic approximation**:

$$ \int_\Omega \mathbf{w} \cdot (\rho \partial_t^2 \mathbf{s}) d\Omega = - \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} - \mathbf{G} ) d\Omega + \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega + \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{T} \cdot \hat{\mathbf{n}} \, d\Gamma $$



#### Boundary conditions
Let's look at the (linearized) boundary conditions for an elastic body under pre-stress $\mathbf{T}^0$ [Dahlen & Tromp, 1998]:

* continuity of traction:
$ \left[ \hat{\mathbf{n}} \cdot \mathbf{T}^{PK1} \right]_{-}^{+} = 0 $

* continuity of normal displacement:
$ \left[ \hat{\mathbf{n}} \cdot \mathbf{s} \right]_{-}^{+} = 0 $

where $\mathbf{T}^{PK1}$ is the first Piola-Kirchhoff stress tensor defined by
$ \mathbf{T}^{PK1} = \mathbf{T}^{L1} + \mathbf{T}^{0} \nabla \cdot \mathbf{s} - (\nabla \mathbf{s})^T \cdot \mathbf{T}^{0} $
with $\mathbf{T}^{L1}$ being the incremental Lagrangian Cauchy stress tensor (which we denoted simply by $\mathbf{T}$ in the equations of motion above).

For a hydrostatic equilibrium, the prestress becomes
$ \mathbf{T}^{0} = - p_0 \, \mathbf{I} $
where $p_0$ is the background hydrostatic pressure, satisfying
$ \nabla p_0 = \rho \mathbf{g} $.
This leads to
$ \mathbf{T}^{PK1} = \mathbf{T}^{L1} - p_0 (\nabla \cdot \mathbf{s}) \mathbf{I} + p_0 (\nabla \mathbf{s})^T $.
The boundary conditions under the quasi-hydrostatic approximation become [Dahlen & Tromp, 1998, table 3.4]:

* continuity of traction:
$ \left[ \hat{\mathbf{n}} \cdot \mathbf{T}^{L1} \right]_{-}^{+} = 0 $

* continuity of normal displacement:
$ \left[ \hat{\mathbf{n}} \cdot \mathbf{s} \right]_{-}^{+} = 0 $

The zero-stress condition on the free surface imposes $\hat{\mathbf{n}} \cdot \mathbf{T}^{L1} = 0$.

> [!NOTE]
> The incremental Lagrangian Cauchy stress $\mathbf{T}^{L1}$ is related to the incremental Eulerian Cauchy stress $\mathbf{T}^{E1}$ by:
>
> $ \mathbf{T}^{L1} = \mathbf{T}^{E1} + \mathbf{s} \cdot \nabla \mathbf{T}^0 $
>
> which under the hydrostatic assumption gives:
>
> $ \mathbf{T}^{L1} = \mathbf{T}^{E1} - \rho (\mathbf{s} \cdot \mathbf{g}) \mathbf{I} = \mathbf{T}^{E1} - \mathbf{G}_1$
>
> since $\nabla \mathbf{T}^0 = - \nabla p_0 \mathbf{I} = - \rho \mathbf{g} \mathbf{I}$ and where we used the previously defined tensor $\mathbf{G}_1 = \rho (\mathbf{s} \cdot \mathbf{g}) \mathbf{I}$ (and $\mathbf{G}_1$ being symmetric, $\mathbf{G}_1^T = \mathbf{G}_1$).
> This distinction between incremental Lagrangian Cauchy stress and Eulerian Cauchy stress becomes important when we have a prestress $\mathbf{T}^0$, like when we consider an elastic medium in a gravity field. Without prestress, we can simply denote the stress tensor as $\mathbf{T}$, having the choice to interprete is as a Lagrangian or Eulerian incremental stress tensor.
>
> Regarding the boundary condition, the continuity of traction $\left[ \hat{\mathbf{n}} \cdot \mathbf{T}^{L1} \right]_{-}^{+} = 0$ imposes $\mathbf{T}^{L1} \hat{\mathbf{n}} = 0$ at the free surface, written using the Eulerian Cauchy stress would be equal to $\mathbf{T}^{E1} \hat{\mathbf{n}} = \rho (\mathbf{s} \cdot \mathbf{g}) \hat{\mathbf{n}} = \mathbf{G}_1 \hat{\mathbf{n}}$. That is, the Eulerian stress must balance the traction coming from the corresponding gravity buoyancy term at the free surface.



#### Comparison to Komatitsch & Tromp (2002)
The weak form given in Komatitsch & Tromp (2002), eq. (8), states (omitting rotation and source terms):

$$  \int_M \rho \mathbf{w} \cdot \partial_t^2 \mathbf{s} \, d^3\mathbf{r} = - \int_M \nabla \mathbf{w} : ( \mathbf{T} + \mathbf{G} ) \, d^3\mathbf{r} + \int_{CMB} p \hat{\mathbf{n}} \cdot \mathbf{w} \, d^2\mathbf{r} - \int_M \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d^3\mathbf{r} $$


Comparison with the weak form derived above, we find:

* a mismatch of the sign of $\mathbf{G}$:

  we find $- \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} - \mathbf{G} ) d\Omega$
  instead of $- \int_M \nabla \mathbf{w} : ( \mathbf{T} + \mathbf{G} ) d^3\mathbf{r}$

* a mismatch of the sign of the $\mathbf{H}$ term:

  we find $+ \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega$
  instead of $- \int_M \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d^3\mathbf{r}$

Regarding the surface term, the traction on the Core-Mantle-Boundary (CMB) $\hat{\mathbf{n}} \cdot \mathbf{T}$ needs to match the traction $-p \hat{\mathbf{n}}$ at the top of the fluid outer core.
Since $\mathbf{T} = (\kappa \nabla \cdot \mathbf{s}) \mathbf{I} = -p \mathbf{I}$ and the normal $\hat{\mathbf{n}}_s = - \hat{\mathbf{n}}_f$, we have $\int_{CMB} \mathbf{w} \cdot \mathbf{T} \cdot \hat{\mathbf{n}}_s \, d^2\mathbf{r} = \int_{CMB} \mathbf{w} \cdot (-p \mathbf{I}) \cdot \hat{\mathbf{n}}_s \, d^2\mathbf{r} = \int_{CMB} \mathbf{w} \cdot ( p \hat{\mathbf{n}}_f ) \, d^2\mathbf{r} = \int_{CMB} p \hat{\mathbf{n}} \cdot \mathbf{w} \, d^2\mathbf{r}$ with the normal $\hat{\mathbf{n}}$ pointing outward of the fluid domain.


The SPECFEM3D Globe implementation applies the quasi-hydrostatic approximation.
It implements the weak form with the $- \mathbf{G}$ and $+ \mathbf{H}$ conventions following our derivation above, thus corrects the typos from the paper.
Since $\mathbf{H}$ is symmetric, the term can equally be written as $+ \int_\Omega \mathbf{w} \cdot ( \rho \mathbf{H} \cdot \mathbf{s} ) d\Omega$.
Finally, the implementation assumes that the surface term is zero at the free surface $\int_{free} \mathbf{w} \cdot \mathbf{T} \cdot \hat{\mathbf{n}} \, d\Gamma = 0 $ to impose a zero-stress condition on the free surface.


#### Free-surface implementation accuracy

SPECFEM3D Cartesian uses the convention that $\mathbf{g}$ points in vertical direction $\hat{\mathbf{z}}$. Thus, the vectors $\mathbf{g}$ and surface normal $\hat{\mathbf{n}}$ are only collinear for a horizontal, flat free surface.
As shown in the appendix, in such a case all free surface terms vanish and the implementation is exact.

However, for a free surface with real topography $\mathbf{g}$ and $\hat{\mathbf{n}}$ are in general not parallel. Real topography is not a level surface, it is hold up by elastic/frictional strength. These are non-hydrostatic prestresses, which were ignored here under the quasi-hydrostatic approximation.
Thus, for a surface meshed with real topography, omitting the free surface terms $-\mathbf{G}^T \cdot \hat{\mathbf{n}}$ will add spurious horizontal terms.
These residuals $- \int_{free} \mathbf{w} \cdot (\mathbf{t}_2 - \mathbf{t}_1) \, d\Gamma $ (see Appendix) scale roughly as $\rho g \, |s| \, \text{sin}(\theta_{slope})$ - small for gentle topography, worth checking for steep topography.
The quasi-hydrostatic implementation in such cases is only a zeroth-order approximation.



### Summary

SPECFEM3D Cartesian currently implements a quasi-hydrostatic approximation for elastic domains (solids) with gravity:

| Parameter | Formulation |
| :--- | :--- |
| **Strong form** | $ \rho \partial_t^2 \mathbf{s} = \nabla \cdot ( \mathbf{T} - \mathbf{G} ) + ( \rho \mathbf{s} ) \cdot \mathbf{H} $ |
| **Gravity stress tensor** | $ \mathbf{G} = \rho \left[ \mathbf{s} \mathbf{g} - ( \mathbf{s} \cdot \mathbf{g} ) \mathbf{I} \right] \quad \text{(non-symmetric)} $ |
| **Gradient of gravity** | $ \mathbf{H} = \nabla \mathbf{g} \quad \text{(symmetric; flat Earth: } H_{zz} = - \partial_z g \text{ only)} $ |
| **Weak form (volume)** | $ - \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} - \mathbf{G} ) d\Omega + \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega $ |
| **Free-surface condition** | linearized Piola-Kirchhoff traction $ \mathbf{T}^{PK1} \cdot \hat{\mathbf{n}} = \mathbf{T}^{L1} \cdot \hat{\mathbf{n}} = 0 $ |
| **Coupling terms** | • fluid-solid: solid receives perturbed fluid pressure $ p^\ast = - \partial_t^2 \chi + \nabla \chi \cdot \mathbf{g} $ |





## Implementation details

SPECFEM3D Cartesian assumes that gravity acts in the negative $z$-direction, thus in Cartesian coordinates $\mathbf{g} = (0, 0, -g)$
with $g > 0$. The gravity acceleration vector (and its vertical derivative) are stored per global mesh point as `minus_g`
(where `minus_g` $= -g < 0$) and `minus_deriv_gravity` (where `minus_deriv_gravity` $= - \partial_z g$).


### Gravity model setup

The flag `GRAVITY` in the `Par_file` enables elasto-gravity simulations.
The gravity setup is specified by:

* with `USE_GRAVITY_MINMAX = .true.`, the gravity acceleration is assumed to vary linearly in depth between the
  user-defined values `GRAVITY_MINMAX_BOTTOM` and `GRAVITY_MINMAX_TOP` (in m/s$^2$);
* otherwise, a 1D PREM-based gravity profile is evaluated using spline interpolation of the radial gravity profile.

In both cases, the values `minus_g(iglob) = - g` and `minus_deriv_gravity(iglob) = - dg` are pre-calculated for all global
mesh points (and optionally output as VTK files for inspection).


### G tensor contribution to the stress

The non-symmetric gravity stress contribution is computed in routine `compute_element_gravity()` whenever `GRAVITY = .true.` during the main stiffness matrix calculation.

The weak-form volume term requires the effective stress tensor $\mathbf{T} - \mathbf{G}$, that is, the contribution
added to the elastic stress tensor $\boldsymbol{\sigma}$ (i.e., $\mathbf{T}$ in the notation above) is $- \mathbf{G}$:

$ \delta \sigma_{ij} = \rho \left[ (s_k g_k) \delta_{ij} - s_i g_j \right] = ( \mathbf{s} \cdot ( \rho \mathbf{g} ) ) \delta_{ij} - s_i ( \rho g_j ) $

In component form, the stress contributions $\delta \sigma_{ij}$ become:

| Component | Contribution |
| :--- | :--- |
| $\delta \sigma_{xx}$ | $+ s_y ( \rho g_y ) + s_z ( \rho g_z )$ |
| $\delta \sigma_{yy}$ | $+ s_x ( \rho g_x ) + s_z ( \rho g_z )$ |
| $\delta \sigma_{zz}$ | $+ s_x ( \rho g_x ) + s_y ( \rho g_y )$ |
| $\delta \sigma_{xy}$ | $- s_x ( \rho g_y )$ |
| $\delta \sigma_{yx}$ | $- s_y ( \rho g_x )$ |
| $\delta \sigma_{xz}$ | $- s_x ( \rho g_z )$ |
| $\delta \sigma_{zx}$ | $- s_z ( \rho g_x )$ |
| $\delta \sigma_{yz}$ | $- s_y ( \rho g_z )$ |
| $\delta \sigma_{zy}$ | $- s_z ( \rho g_y )$ |

With the Cartesian convention $\mathbf{g} = (0,0, -g)$, only the $z$-component $g_z$ is non-zero, such that, for example,
$\sigma_{xx}$ gets a contribution $\delta \sigma_{xx} = + s_z ( \rho g_z )$, $\sigma_{xz}$ gets $- s_x ( \rho g_z )$, but the contribution for $\sigma_{zx}$ vanishes.
Note that the stress tensor becomes non-symmetric, e.g., $\sigma_{xz} \neq \sigma_{zx}$ (in general).


> [!NOTE]
> The weak form of the divergence of a non-symmetric tensor $\mathbf{G}$,
> with the convention $(\nabla \cdot \mathbf{G})_i = \partial_k G_{ki}$, is:
>
> $$ \int_\Omega \mathbf{w} \cdot ( \nabla \cdot \mathbf{G} ) d\Omega = \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}} \, d\Gamma - \int_\Omega \nabla \mathbf{w} : \mathbf{G} \, d\Omega $$
>
> which is consistent with the derivation of the weak form above.

For **PML elements**, the same gravity contributions are applied as for regular elements:
the $- \mathbf{G}$ stress contribution is added to the stress tensor inside `pml_compute_memory_variables_elastic()`
(using the displacement at the GLL point before forming the non-symmetric dot product with the test vector), and the
$\rho \mathbf{s} \cdot \mathbf{H}$ term is added during the assembly in `compute_forces_viscoelastic_PML()`.
The gravity terms use the un-convolved displacement values, consistent with the other physical (non-PML) contributions.


### Weak form assembly

The stress divergence assembly is done in the `compute_forces_**` routines which uses the non-symmetric form of the dot product
with the test vector (which is also needed for PML), followed by the global assembly with a global minus sign.

Since the gravity contribution $- \mathbf{G}$ has been added to the stress tensor before the assembly, this realizes the weak-form
volume term
$ - \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} - \mathbf{G} ) d\Omega $

At the free surface, no additional surface terms are applied (the free-surface faces are skipped in the element integration),
which implements the natural boundary condition $\mathbf{T}^{L1} \cdot \hat{\mathbf{n}} = 0$ in the quasi-hydrostatic approximation.


### H term contribution

The $\mathbf{H} = \nabla \mathbf{g}$ contribution is computed during the same `compute_forces_**` routines and stored
in the vector `rho_s_H` $ = \int \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega \quad \rightarrow \quad \text{factor} \, \rho ( s_x H_{xz} + s_y H_{yz} + s_z H_{zz} ) $

Since $\mathbf{g} = - \nabla \Phi$, the tensor $\mathbf{H} = \nabla \mathbf{g}$
is symmetric and the product can be written as $\rho \mathbf{H} \cdot \mathbf{s} = \rho \mathbf{s} \cdot \mathbf{H}$.

> [!NOTE]
> In a spherical Earth geometry, the horizontal components account for the curvature of the Earth,
> $H_{xx} = H_{yy} = - g / r$ (if we move horizontally by $dx$, the "down" direction tilts slightly, which creates a change
> in the $x$- and $y$-components correspondingly).
>
> In the Cartesian implementation for a flat Earth, gravity is assumed to act
> only in the negative $z$-direction and these curvature terms are set to zero
> and the only non-zero component is `Hzzl = minus_deriv_gravity(iglob)`


The `rho_s_H` contribution is added **positively** to the acceleration (RHS accumulator), consistent with the weak form
$+ \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega$.
Note that for a vertically constant gravitational acceleration, $dg = 0$, and the $\mathbf{H}$ term vanishes entirely.


### Sign conventions

The variable `minus_g` implements $-g < 0$, i.e., gravity acts in negative $z$-direction; `minus_deriv_gravity` equals $- \partial_z g$. The stress contribution $- \mathbf{G}$ is done by $\delta \sigma_{ij} = ( \mathbf{s} \cdot ( \rho \mathbf{g} ) ) \delta_{ij} - s_i ( \rho g_j )$.
The $\mathbf{H}$ term is $+ \rho \mathbf{s} \cdot \mathbf{H}$ added to the acceleration.
The right-hand side weak form implemented is $- \int_\Omega \nabla \mathbf{w} : ( \mathbf{T} - \mathbf{G} ) d\Omega + \int_\Omega \rho \mathbf{s} \cdot \mathbf{H} \cdot \mathbf{w} \, d\Omega$.
On the free surface, the natural boundary under a quasi-hydrostatic approximation implements $(\mathbf{T} - \mathbf{G}^T ) \cdot \hat{\mathbf{n}} = 0$, i.e., no surface terms added.


### Coupling fluid-solid domains

The elastic side of the fluid-solid coupling receives the perturbed fluid pressure $p^\ast$ as a traction on the interface.
With gravity, the perturbed fluid pressure is $p^\ast = -\kappa \nabla \cdot \mathbf{s} = - \partial_t^2 \chi + \nabla \chi \cdot \mathbf{g}$
(see [README_acoustic_gravity_free_surface.md](README_acoustic_gravity_free_surface.md)).
This is implemented in the `compute_coupling_**` routines where $\nabla \chi \cdot \mathbf{g} = - g \, \partial_z \chi$ for the vertical gravity convention.



## Appendix

### Weak form of the divergence of G

The tensor $\mathbf{G} = \rho [ \mathbf{s} \mathbf{g} - ( \mathbf{s} \cdot \mathbf{g} ) \mathbf{I} ]$ is non-symmetric
(since $\mathbf{s} \mathbf{g} \neq \mathbf{g} \mathbf{s} = ( \mathbf{s} \mathbf{g} )^T$ in general), and thus the weak form of its
divergence needs care with transposed indices. In index notation, using the convention $(\nabla \cdot \mathbf{G})_i = \partial_k G_{ki}$:

$ \int_\Omega w_i \partial_k G_{ki} d\Omega = \int_\Omega \partial_k ( G_{ki} w_i ) d\Omega - \int_\Omega G_{ki} \partial_k w_i d\Omega $

Applying the divergence theorem and identifying the tensor contractions:

* surface integrand: $G_{ki} w_i n_k = w_i G_{ik}^T n_k = \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}}$
* volume integrand: $G_{ki} \partial_k w_i = \mathbf{G} : \nabla \mathbf{w} = \nabla \mathbf{w} : \mathbf{G}$

which gives the weak form

$ \int_\Omega \mathbf{w} \cdot ( \nabla \cdot \mathbf{G} ) d\Omega = \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}} \, d\Gamma - \int_\Omega \nabla \mathbf{w} : \mathbf{G} \, d\Omega $

For the separated tensors, $\mathbf{G}_1$ is symmetric and thus $\nabla \cdot \mathbf{G}_1$ leads to a surface term
$\mathbf{w} \cdot ( \mathbf{G}_1 \hat{\mathbf{n}} )$, while the non-symmetric $\mathbf{G}_2$ leads to
$\mathbf{w} \cdot ( \mathbf{G}_2^T \hat{\mathbf{n}} )$. Note that the $\mathbf{H}$ term shows up explicitly in the strong form
when using the tensor $\mathbf{G}$ for the divergence term; starting the derivation from the separated gravity terms instead,
the $\mathbf{H}$ term appears directly in the weak form of the 2. gravity term (see main text).

The total surface integrand can also be written using a double cross product:

$ ( \rho \mathbf{s} \cdot \mathbf{g} ) \mathbf{w} - ( \mathbf{w} \cdot \mathbf{g} ) ( \rho \mathbf{s} ) = \mathbf{g} \times \left[ \mathbf{w} \times ( \rho \mathbf{s} ) \right] $

Assuming $\mathbf{g}$ is parallel to the normal $\hat{\mathbf{n}}$, this term dotted with $\hat{\mathbf{n}}$ cancels out.
This holds for the quasi-hydrostatic approximation, a flat free surface or a setup with a purely spherical Earth where $\mathbf{g} = - g_0 \hat{\mathbf{r}}$ is radial and the surface normal is radial as well;
adding ellipticity and topography would break this assumption.
The general index-notation formulation with $\mathbf{G}^T$ given above avoids this restriction.


### H tensor components

In a general spherical Earth geometry (with colatitude $\theta$ and longitude $\phi$), the Cartesian components of
$\mathbf{H} = \nabla \mathbf{g}$ obtained from the radial gravity profile are:

$ H_{xx} = \frac{- g}{r} ( \cos^2 \phi \cos^2 \theta + \sin^2 \phi ) + \cos^2 \phi \, ( - \partial_r g ) \sin^2 \theta $

$ H_{yy} = \frac{- g}{r} ( \cos^2 \phi + \cos^2 \theta \sin^2 \phi ) + ( - \partial_r g ) \sin^2 \phi \sin^2 \theta $

$ H_{zz} = \cos^2 \theta ( - \partial_r g ) + \frac{- g}{r} \sin^2 \theta $

$ H_{xy} = \cos \phi \left( - \partial_r g + \frac{g}{r} \right) \sin \phi \sin^2 \theta, \quad H_{xz}, H_{yz} \ \text{analogous} $

For the vertical direction (colatitude $\theta = 0$, $\sin \theta = 0$), this simplifies to:

$ H_{xx} = H_{yy} = \frac{- g}{r}, \quad H_{zz} = - \partial_r g, \quad H_{xy} = H_{xz} = H_{yz} = 0 $

where the components $H_{xx} = H_{yy} = - g / r$ account for the curvature of the Earth:
if we move horizontally by $dx$, the "down" direction tilts slightly, which creates a change in the
$x$- and $y$-components correspondingly.

For a flat Earth in the Cartesian implementation, these curvature terms are neglected ($H_{xx} = H_{yy} = 0$)
and only the vertical gradient $H_{zz} = - \partial_z g$ is retained (stored as `minus_deriv_gravity`).


### Considerations regarding the free-surface

In the elasto-gravity equations of motion, the initial state of the Earth is no longer stress-free, but in a pre-stressed state.
We assume an initial hydrostatic equilibrium where the background hydrostatic pressure $p_0$ balances out the background
gravitational pull, $\nabla p_0 = \rho \mathbf{g}$.

As we integrate over the undeformed reference volume $\Omega$, the boundary conditions have to be evaluated on the undeformed
reference surface $\partial \Omega$. The first Piola-Kirchhoff stress tensor maps the true forces on the deformed and tilted surface
back to the initial reference surface.

The linearized Piola-Kirchhoff traction condition on the free surface is
$ \mathbf{T}^{PK1} \cdot \hat{\mathbf{n}} = 0 $.
For a hydrostatic prestress, $\mathbf{T}^0 = -p_0 \mathbf{I}$, and $ \mathbf{T}^{PK1} = \mathbf{T}^{L1} - p_0 (\nabla \cdot \mathbf{s}) \mathbf{I} + p_0 (\nabla \mathbf{s})^T$. The background pressure $p_0$ is zero at the free surface, thus the boundary condition on the free surface always translates to
$ \mathbf{T}^{L1} \cdot \hat{\mathbf{n}} = 0 $,
i.e., the free surface is a natural zero-traction boundary of the weak form.
Under the quasi-hydrostatic approximation, no additional surface terms need to be added in the
spectral-element discretization and the free-surface integral in the weak form vanishes.


Looking at the $\mathbf{G}^T \cdot \hat{\mathbf{n}} = \left( \mathbf{G}_2^T - \mathbf{G}_1^T \right) \cdot \hat{\mathbf{n}}$ terms, they account for two physical effects:

* **Buoyancy effect $- \mathbf{G}_1^T \cdot \hat{\mathbf{n}} = - \rho (\mathbf{s} \cdot \mathbf{g}) \hat{\mathbf{n}}$:**
  A particle on the Earth's surface pushed upward by the seismic wave displacement $\mathbf{s}$ experiences a change of the
  local background pressure $\delta p = \mathbf{s} \cdot \nabla p_0 = \rho (\mathbf{s} \cdot \mathbf{g})$.
  This pressure change acts normal to the surface, leading to the restoring force $- \rho (\mathbf{s} \cdot \mathbf{g}) \hat{\mathbf{n}}$.

* **Tilt effect $\mathbf{G}_2^T \cdot \hat{\mathbf{n}} = \rho \mathbf{g} (\mathbf{s} \cdot \hat{\mathbf{n}})$:**
  Since the physical surface deforms, it also stretches and tilts. The normal vector $\hat{\mathbf{n}}$ changes direction slightly,
  and the mapping of the unperturbed background pressure acting on the newly tilted surface area yields the
  $\rho \mathbf{g} (\mathbf{s} \cdot \hat{\mathbf{n}})$ restoring force.
  Since at the free surface the background pressure must be zero, this tilt effect vanishes and only applies to internal discontinuity surfaces.

In summary, for the surface term $\int_{\partial \Omega} \mathbf{w} \cdot \left( \mathbf{T} - \mathbf{G}^T \right) \cdot \hat{\mathbf{n}} \, d\Gamma$ to vanish in the general weak form, the incremental elastic stress $\mathbf{T}$ at the boundary would need to perfectly balance the apparent forces
generated by moving the boundary through the background gravity/pressure field $\mathbf{G}^T$.
The boundary condition only imposes $\left[ \hat{\mathbf{n}} \cdot \mathbf{T}^{L1} \right]_{-}^{+} = 0$. Thus, the $\mathbf{G}^T$ terms would need to be evaluated on the discontinuity surfaces.


#### Boundary tractions at a flat surface

Let's look at the extra surface boundary integral $- \int_{\partial \Omega} \mathbf{w} \cdot \mathbf{G}^T \cdot \hat{\mathbf{n}} \, d\Gamma $, in particular the term $\mathbf{G}^T \cdot \hat{\mathbf{n}} = (\mathbf{G}_2^T - \mathbf{G}_1^T) \cdot \hat{\mathbf{n}}$, for a flat surface where $\mathbf{g}$ and $\hat{\mathbf{n}}$ are parallel.
Evaluating the individual boundary tractions $\mathbf{t}_1 = \mathbf{G}^T_1 \cdot \hat{\mathbf{n}}$ and $\mathbf{t}_2 = \mathbf{G}^T_2 \cdot \hat{\mathbf{n}}$
at a flat surface with $\hat{\mathbf{n}} = \hat{\mathbf{z}}$ and $\mathbf{g} = - g \hat{\mathbf{z}}$:

$ \mathbf{t}_1 = \mathbf{G}^T_1 \cdot \hat{\mathbf{n}} = \mathbf{G}_1 \cdot \hat{\mathbf{n}} = \rho \, (\mathbf{s} \cdot \mathbf{g}) \mathbf{I} \cdot \hat{\mathbf{n}} = \rho \, (\mathbf{s} \cdot \mathbf{g}) \, \hat{\mathbf{n}} = \rho \, ( - g s_z ) \, \hat{\mathbf{z}} $

$ \mathbf{t}_2 = \mathbf{G}^T_2 \cdot \hat{\mathbf{n}} = \rho \, (\mathbf{s} \otimes \mathbf{g} )^T \cdot \hat{\mathbf{n}} = \rho \, (\mathbf{g} \otimes \mathbf{s} ) \cdot \hat{\mathbf{n}} =  \rho \, \mathbf{g} ( \mathbf{s} \cdot \hat{\mathbf{n}} ) = \rho \, (- g \hat{\mathbf{z}}) \, s_z = \rho \, ( - g s_z ) \, \hat{\mathbf{z}} $

The first term $\mathbf{t}_1$ is the exact, physical vertical restoring force required for surface waves
(e.g., tsunamis, Rayleigh waves), while the second term $\mathbf{t}_2$ is the tilt effect due to the stretching and tilting
of the surface when the wave passes through. For a flat surface with $\mathbf{g}$ parallel to $\hat{\mathbf{n}}$, the two terms
cancel in the combined surface traction $\mathbf{G}^T \cdot \hat{\mathbf{n}}$ such that the usual stress-free condition
$\mathbf{T} \cdot \hat{\mathbf{n}} = 0$ is recovered.

For a surface with topography and arbitrary directions of $\hat{\mathbf{n}}$ and $\mathbf{g}$, the two tractions are:

$ \mathbf{t}_1 = \mathbf{G}^T_1 \cdot \hat{\mathbf{n}} = \rho \, (\mathbf{s} \cdot \mathbf{g}) \, \hat{\mathbf{n}}$

$ \mathbf{t}_2 = \mathbf{G}^T_2 \cdot \hat{\mathbf{n}} = \rho \, \mathbf{g} ( \mathbf{s} \cdot \hat{\mathbf{n}} ) $

Therefore,

$ \mathbf{G}^T \cdot \hat{\mathbf{n}} = \mathbf{t}_2 - \mathbf{t}_1 = \rho \, \left[ \mathbf{g} \left( \mathbf{s} \cdot \hat{\mathbf{n}} \right) - \hat{\mathbf{n}} \, \left( \mathbf{s} \cdot \mathbf{g} \right) \right] $

Note that $\mathbf{t}_1$ is always normal to the surface, whereas $\mathbf{t}_2$ is always parallel to $\mathbf{g}$. Thus, their difference has in general a tangential component and won't cancel out.


#### Unified tensor G formulation and the free-surface boundary condition

The unified tensor formulation with the effective stress $\boldsymbol{\sigma}^{\text{total}} = \boldsymbol{\sigma} - \mathbf{G}$
is mathematically valid in the domain interior. However, care must be taken not to interpret $\boldsymbol{\sigma}^{\text{total}}$
as a standard (symmetric) stress tensor at the free surface.

By imposing $\boldsymbol{\sigma}^{\text{total}} \hat{\mathbf{n}} = \mathbf{0}$ as a standard traction-free condition, we would
inadvertently force the elastic traction to balance the unified gravitational traction $\mathbf{t}_G = \mathbf{G}^T \cdot \hat{\mathbf{n}} = \mathbf{t}_2 - \mathbf{t}_1$.
Substituting the flat-surface results from above:

$ \mathbf{t}_G = ( - \rho g \mathbf{s} ) - ( - \rho g s_z \hat{\mathbf{z}} ) = \begin{pmatrix} - \rho g s_x \\ - \rho g s_y \\ 0 \end{pmatrix} $

That is, the critical vertical restoring force ($- \rho g s_z$) would completely cancel out, and spurious horizontal shear tractions
($- \rho g s_x, - \rho g s_y$) would be introduced.

The physically correct free-surface condition is instead given by the linearized Piola-Kirchhoff traction condition
$\mathbf{T}^{PK1} \cdot \hat{\mathbf{n}} = 0$, which under the quasi-hydrostatic approximation or for a flat surface with $\mathbf{g} \parallel \hat{\mathbf{n}}$
reduces to the standard stress-free condition $\mathbf{T} \cdot \hat{\mathbf{n}} = 0$, such that the free surface integral vanishes in the weak form.

In the implementation, the natural boundary treatment of the spectral-element discretization (omitting the surface integral on
free-surface faces) realizes exactly this condition. The volume body forces (the vertical restoring force from $\mathbf{G}_1$
absorbed into the diagonal of the stress tensor, and the $\nabla \cdot \mathbf{G}_2$ divergence term as a volume body force)
are handled by the element contributions of the effective stress $\mathbf{T} - \mathbf{G}$ and the $\mathbf{H}$ term.

## References

* Komatitsch, D., and Tromp, J. (2002),
  Spectral-element simulations of global seismic wave propagation — II. Three-dimensional models, oceans, rotation and self-gravitation.
  Geophys. J. Int., 150: 303-318.
  [doi: 10.1046/j.1365-246X.2002.01716.x](https://doi.org/10.1046/j.1365-246X.2002.01716.x)

* Komatitsch, D., Tsuboi, S. and Tromp, J. (2005),
  The Spectral-Element Method in Seismology.
  In Seismic Earth: Array Analysis of Broadband Seismograms (eds A. Levander and G. Nolet).
  [doi: 10.1029/157GM13](https://doi.org/10.1029/157GM13)

* Dahlen, F. A., and Tromp, J. (1998),
  Theoretical Global Seismology.
  Princeton University Press, Princeton, New Jersey, USA.

* Peter, D., Komatitsch, D., Luo, Y., Martin, R., Le Goff, N., Casarotti, E., Le Loher, P., Magnoni, F.,
  Liu, Q., Blitz, C., Nissen-Meyer, T., Basini, P. and Tromp, J. (2011),
  Forward and adjoint simulations of seismic wave propagation on fully unstructured hexahedral meshes.
  Geophys. J. Int., 186: 721-739.
  [doi: 10.1111/j.1365-246X.2011.05044.x](https://doi.org/10.1111/j.1365-246X.2011.05044.x)
