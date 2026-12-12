# Acoustic domain - implementation details

This document details the mathematical formulation and implementation of gravity in acoustic (fluid) domains in SPECFEM3D Cartesian,
including the volume body force, dynamic free-surface condition, and fluid-solid interface coupling.



## Equations of Motion for Fluid Domains

The equations of motion under gravity can be written as (Komatitsch et al. 2005):

$$ \rho \partial_t^2 \mathbf{s} = \nabla \cdot \mathbf{T} + \nabla (\rho \mathbf{s} \cdot \mathbf{g}) - \nabla \cdot (\rho \mathbf{s}) \mathbf{g} - \rho \nabla \phi + \mathbf{f}$$

where $\mathbf{s}$ is displacement, density $\rho$, stress tensor $\mathbf{T}$, gravitational acceleration $\mathbf{g}$
and the gravitational perturbation potential $\phi$.
Under the Cowling approximation, the gravitational perturbation potential $\phi$ is set to zero.
Further omitting the source $\mathbf{f}$ for a moment, the resulting equation becomes:

$$ \rho \partial_t^2 \mathbf{s} = \nabla \cdot \mathbf{T} + \nabla (\rho \mathbf{s} \cdot \mathbf{g}) - \nabla \cdot (\rho \mathbf{s}) \mathbf{g} $$

For an inviscid fluid, the fluid stress can be set to $\mathbf{T} = (\kappa \nabla \cdot \mathbf{s}) \mathbf{I}$, with $\kappa$ being the bulk modulus of the fluid.
The stress divergence term thus becomes $\nabla \cdot \left( (\kappa \nabla \cdot \mathbf{s} ) \mathbf{I} \right) = \nabla (\kappa \nabla \cdot \mathbf{s})$ and we can write the governing equations of motion as:

$$ \rho \partial_t^2 \mathbf{s} = \nabla ( \kappa \nabla \cdot \mathbf{s} + \rho \mathbf{s} \cdot \mathbf{g}) - \nabla \cdot (\rho \mathbf{s}) \mathbf{g} $$

In particular, in this formulation we find two additional gravity terms that make for the buoyancy force in the equations of motion, a gradient term $\nabla (\rho \mathbf{s} \cdot \mathbf{g})$ and a divergence term $- \nabla \cdot (\rho \mathbf{s}) \mathbf{g}$.
This general expression will allow for internal gravity waves in the fluid.


### 1. No Gravity Case

Ignoring the gravity terms, the acoustic wave equation simply becomes:

$$ \rho \partial_t^2 \mathbf{s} = \nabla (\kappa \nabla \cdot \mathbf{s}) $$

Substitute the scalar potential definition $\mathbf{s} = \frac{1}{\rho} \nabla \chi$:

$$ \rho \partial_t^2 \left( \frac{1}{\rho} \nabla \chi \right) = \nabla \left( \kappa \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) \right) $$

Since density $\rho$ is time-invariant, the time derivative commutes:

$$ \nabla (\partial_t^2 \chi) = \nabla \left( \kappa \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) \right) $$

Integrating spatially removes the gradient operator, and with a boundary condition that the medium is at rest in the beginning
we can write the scalar potential equation:

$$ \partial_t^2 \chi = \kappa \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) $$

In the SPECFEM3D Cartesian implementation, we divide by $\kappa$ to move it to the left-hand side
such that it can be handled by the mass matrix (Peter et al. 2011):

$$ \frac{1}{\kappa} \partial_t^2 \chi = \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) $$


##### Pressure

Pressure $p$ is defined as $p = - \kappa \nabla \cdot \mathbf{s}$, which becomes

$$ p = - \kappa \nabla \cdot \mathbf{s} = - \kappa \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) = - \partial_t^2 \chi $$


##### Free-surface condition

At the free surface, the fluid is assumed to be stress free, i.e., has a pressure-release condition.
This implies a Dirichlet boundary with a zero-pressure enforcement by setting potential $\partial_t^2 \chi = 0$ at free surface nodes.

##### Coupling fluid-solid domains

Coupling fluid and solid domains imposes the continuity of displacement and traction in normal direction of the interface.
Let $\hat{\mathbf{n}}_f$ be the outward unit normal of the acoustic (fluid) domain,
and $\hat{\mathbf{n}}_s$ be the outward unit normal of the elastic (solid) domain.
Along the coupling interface $\Gamma$, it is $\hat{\mathbf{n}}_s = - \hat{\mathbf{n}}_f$.


In SPECFEM3D Cartesian, we loop over acoustic elements as reference elements, so the stored normal $\hat{\mathbf{n}} = \hat{\mathbf{n}}_f$
points outward of the fluid into the solid. This will lead to a sign flip for the coupling terms of the elastic domain.

##### Summary

| Parameter | Formulation |
| :--- | :--- |
| **Scalar Potential Equation** | $$ \frac{1}{\kappa} \partial_t^2 \chi = \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) $$ |
| **Displacement Definition** | $$ \mathbf{s} = \frac{1}{\rho} \nabla \chi $$ |
| **Pressure Formulation** | $$ p = - \partial_t^2 \chi $$ |
| **Coupling Terms** | • fluid-solid: continuity of normal displacement $$ \frac{1}{\rho_{f}} \nabla \chi \cdot \hat{\mathbf{n}}_f = \mathbf{s}_s \cdot \hat{\mathbf{n}}_f $$ |
|                    | • solid-fluid: continuity of traction $$ \mathbf{w} \cdot \mathbf{T}_s \cdot \hat{\mathbf{n}}_s = - p \, \mathbf{w} \cdot \hat{\mathbf{n}}_s = - \partial_t^2 \chi \, \mathbf{w} \cdot \hat{\mathbf{n}}_f $$ |
| **Free-surface condition** | zero-pressure condition $$ \partial_t^2 \chi = 0 $$ |



### 2. Gravity Case

#### Approximation w/out buoyancy's divergence term

As seen at the beginning, under the Cowling approximation the governing equations of motion for the fluid are:

$$ \rho \partial_t^2 \mathbf{s} = \nabla \left( \kappa \nabla \cdot \mathbf{s} + \rho \mathbf{s} \cdot \mathbf{g} \right) - \nabla \cdot (\rho \mathbf{s}) \mathbf{g} $$

The last right-hand side term $- \nabla \cdot (\rho \mathbf{s}) \mathbf{g}$ is the buoyancy's divergence term.
We now assume that for typical seismic frequency ranges (periods between 0.1 to 100 s) the first two rhs-terms will dominate
and this last term will be small compared to them.
For very low-frequency tsunami waves, this assumption might not hold anymore and needs to be revisited.
That is, from analysing the frequency scaling of the terms, the last term is negligible when $\frac{g}{c \omega} \ll 1$,
i.e., roughly when the wave period $T \ll \frac{2 \pi c}{g}$ (~16 min for sea water).


Neglecting the buoyancy's divergence term will greatly simplify the equation, especially when we introduce the fluid potential.
Under this assumption, we solve:

$$ \rho \partial_t^2 \mathbf{s} = \nabla \left( \kappa \nabla \cdot \mathbf{s} + \rho \mathbf{s} \cdot \mathbf{g} \right) $$



For this simplified fluid equation, we introduce the same fluid potential $\chi$ as above for the no-gravity case, namely $\mathbf{s} = \frac{1}{\rho} \nabla \chi$. The equations of motion becomes:

$$ \rho \partial_t^2 (\frac{1}{\rho} \nabla \chi) = \nabla \left( \kappa \nabla \cdot (\frac{1}{\rho} \nabla \chi) + \rho (\frac{1}{\rho} \nabla \chi) \cdot \mathbf{g} \right) $$

For a time-invariant density and by switching the ordering of time and spatial derivatives, we can write both sides as gradient terms:

$$ \nabla \left( \partial_t^2 \chi \right) = \nabla \left( \kappa \nabla \cdot (\frac{1}{\rho} \nabla \chi) +  \nabla \chi \cdot \mathbf{g} \right) $$

Having both sides written as gradient terms makes the following step trivial. Note that if we would have kept the buoyancy's divergence term, the right-hand side could not be expressed simply by a gradient anymore for our potential definition.
Integrating spatially both sides and with the boundary condition that the fluid is at rest in the beginning, we find the fluid potential equation:

$$ \partial_t^2 \chi = \kappa \nabla \cdot (\frac{1}{\rho} \nabla \chi) +  \nabla \chi \cdot \mathbf{g} $$

and again, by moving $\kappa$ to the left-hand side we find a very similar equation as in the no-gravity case with only one extra gravity term:

$$ \frac{1}{\kappa} \partial_t^2 \chi = \nabla \cdot (\frac{1}{\rho} \nabla \chi) + \frac{1}{\kappa} \nabla \chi \cdot \mathbf{g} $$

This equation holds equally for a medium with homogeneous as well as non-homogeneous density.
In particular, the equation holds for fluids with spatially varying model parameters, for example stemming from ocean temperature or salinity distributions.


Gravity thus introduces a volume force $\frac{1}{\kappa} \nabla \chi \cdot \mathbf{g} = \frac{1}{\kappa} \rho \mathbf{s} \cdot \mathbf{g}$ in the acoustic equation. The corresponding hydrostatic restoring pressure $\rho \mathbf{s} \cdot \mathbf{g}$ will also affect the boundary condition in the following.


###### Weak form
The weak form of the fluid equation is obtained by multiplying with a scalar test function $w$ and integrating over the whole fluid domain $\Omega$:

$$ \int_\Omega w \frac{1}{\kappa} \partial_t^2 \chi d\Omega = \int_\Omega w \left( \nabla \cdot (\frac{1}{\rho} \nabla \chi) \right) d\Omega + \int_\Omega w \left( \frac{1}{\kappa} \nabla \chi \cdot \mathbf{g} \right) d\Omega $$

Expanding the first right-hand side term:

$$ \int_\Omega w \left( \nabla \cdot (\frac{1}{\rho} \nabla \chi) \right) d\Omega = \int_\Omega \nabla \cdot \left( w  (\frac{1}{\rho} \nabla \chi) \right) d\Omega - \int_\Omega \nabla w \cdot (\frac{1}{\rho} \nabla \chi) d\Omega $$

and using the divergence theorem:

$$ \int_\Omega w \left( \nabla \cdot (\frac{1}{\rho} \nabla \chi) \right) d\Omega = \int_\Gamma w \left( \frac{1}{\rho} \nabla \chi \right) \cdot \hat{\mathbf{n}}_f d\Gamma - \int_\Omega \nabla w \cdot \left( \frac{1}{\rho} \nabla \chi \right) d\Omega $$

where $\Gamma$ is the surface of the domain (either free surface or coupling surface to a solid domain).
This yields the weak-form equation of the fluid potential under gravity:

$$ \int_\Omega w \frac{1}{\kappa} \ddot{\chi} d\Omega = - \int_\Omega \nabla w \cdot (\frac{1}{\rho} \nabla \chi) d\Omega + \int_\Omega w \left( \frac{1}{\kappa} \nabla \chi \cdot \mathbf{g} \right) d\Omega + \int_\Gamma w  (\frac{1}{\rho} \nabla \chi) \cdot \hat{\mathbf{n}}_f d\Gamma $$

where we used the dot-notation for the time derivatives, i.e., $\partial_t^2 \chi = \ddot{\chi}$.

##### Pressure

Regarding pressure, we can write the total fluid pressure under a background hydrostatic equilibrium:

$$ p = - \kappa \nabla \cdot \mathbf{s} - \rho \mathbf{s} \cdot \mathbf{g} $$

With the potential definition and the corresponding potential equation, it follows that

$$ p = - \kappa \nabla \cdot (\frac{1}{\rho} \nabla \chi) - \rho (\frac{1}{\rho} \nabla \chi) \cdot \mathbf{g} $$

and thus the total pressure is simply:

$$ p = - \partial_t^2 \chi $$

However, if we follow Komatitsch et al. (2005) and look only at the fluid stress $T = (\kappa \nabla \cdot \mathbf{s}) \mathbf{I} = - p^\ast \mathbf{I}$,
the corresponding perturbed fluid pressure is defined by:

$$ p^\ast = - \kappa \nabla \cdot \mathbf{s} $$

and in this case:

$$ p^\ast = - \kappa \nabla \cdot \mathbf{s} - \rho \mathbf{s} \cdot \mathbf{g} + \rho \mathbf{s} \cdot \mathbf{g} = - \partial_t^2 \chi + \rho \mathbf{s} \cdot \mathbf{g} $$

Therefore:

$$ p^\ast = - \partial_t^2 \chi + \nabla \chi \cdot \mathbf{g} $$

This last expression will be used when coupling solid and fluid domains to ensure the continuity of traction.


##### Free-surface condition

With gravity, the pressure at the free surface is tied to the free-surface elevation $\eta$ through the hydrostatic restoring pressure:

$$ p = \rho g \eta $$

The kinematic condition connects the normal displacement to elevation $\eta$:

$$ \mathbf{s} \cdot \hat{\mathbf{n}}_f = \eta $$

At the top free surface, substituting pressure $p = - \partial_t^2 \chi = - \ddot{\chi}$ gives:

$$ \eta = - \frac{1}{\rho g} \ddot{\chi} $$


Looking at the boundary term in the weak form, we see that

$$ \int_\Gamma w  \left( \frac{1}{\rho} \nabla \chi \right) \cdot \hat{\mathbf{n}}_f d\Gamma = \int_\Gamma w  \left( \mathbf{s} \cdot \hat{\mathbf{n}}_f \right) d\Gamma = \int_{\Gamma_{free}} w \eta d\Gamma_{free} $$

Substituting $\eta$ into this weak-form boundary contribution yields:

$$ \int_{\Gamma_{free}} w \left( -\frac{1}{\rho g} \ddot{\chi} \right)  d\Gamma_{free} = - \int_{\Gamma_{free}} w \frac{1}{\rho g} \ddot{\chi} d\Gamma_{free} $$

Because this term multiplies the second time derivative $\ddot{\chi}$, we can move it to the left-hand side term of the weak-form potential equation. It is then implemented as a **positive addition to the acoustic mass matrix** for the surface nodes such that their total mass matrix $\mathbf{M}$ becomes:

$$ \mathbf{M} = \mathbf{M}_V + \mathbf{M}_g $$

with the original volume mass matrix $\mathbf{M}_V \sim \int \frac{1}{\kappa} w d\Omega$ and the surface gravity mass matrix contribution $\mathbf{M}_g \sim \int \frac{1}{\rho g} w d\Gamma$ for nodes on the free surface.
Note that this modification of the mass matrix in principle also affects the stability and CFL condition of the simulation.
However, this only applies to free surface nodes and is likely negligible, but users might need extra care when choosing an appropriate time step `DT`.


> [!NOTE]
> The fluid potential equation under this approximation leads to the fluid equation used by Hou et al. (2026)
> to model coupled 2D earthquake-tsunami simulations.
> Their 2D acoustic equation however is written for constant density such that the term $\nabla \cdot (\frac{1}{\rho} \nabla \chi) = \frac{1}{\rho} \nabla^2 \chi$.
> Also, their solid-fluid interface couples the total fluid pressure $p$ with the solid stress.
> However, their free-surface condition is the same as derived here.
>
> Note that Hou et al. (2026) demonstrate that their implementation is still accurate for modeling tsunamis waves even at longer periods
> (phase velocities between 200 - 2,000 s periods, Figure 6).
> This shows that the buoyancy's divergence term in the original fluid equation $\nabla \cdot (\rho \mathbf{s}) \mathbf{g}$
> is much smaller than the free-surface condition term, and thus can be neglected for seismic period ranges.
>
> We currently use this same approximation in SPECFEM3D Cartesian for fluids with gravity.
> The implementation is using the more general potential equation derived above such that also a non-homogeneous density can be dealt with.
> Furthermore, we follow Komatitsch et al. (2005) and couple the perturbed fluid pressure $p^\ast$ with the solid stress.


##### Implementation
SPECFEM3D Cartesian assumes that gravity acts in the negative $z$-direction, thus in Cartesian coordinates $\mathbf{g} = (0, 0, -g)$ with $g > 0$, and
the gravity acceleration vector is stored as `minus_g` (where `minus_g` $= -g < 0$).
With this convention, the gravity volume term $\frac{1}{\kappa} \nabla \chi \cdot \mathbf{g}$ simplifies to:

$$ \frac{1}{\kappa} \nabla \chi \cdot \mathbf{g} = - g \frac{1}{\kappa} \partial_z \chi $$

Since $\nabla \chi$ is also computed for the stiffness matrix, the implementation of the gravity contribution will take advantage of this and happen in the same routine.

For **PML elements**, the gravity volume term is added as well using the potential gradient `PML_dpotential_dzl` before the PML convolution is applied, consistent with the non-PML elements.


##### Coupling fluid-solid domains

At fluid-solid interfaces, we must enforce the continuity of displacement and traction normal to the interface surface.
From the weak form of the fluid potential above, we see that the boundary integral at the interface to a solid domain can
enforce the continuity of displacement $\mathbf{s}_f \cdot \hat{\mathbf{n}}_f = \mathbf{s}_s \cdot \hat{\mathbf{n}}_f$
by replacing the fluid displacement $\mathbf{s}_f$ with the solid one $\mathbf{s}_s$:

$$ \int_\Gamma w \left( \frac{1}{\rho} \nabla \chi \right) \cdot \hat{\mathbf{n}}_f d\Gamma = \int_\Gamma w  \mathbf{s}_{s} \cdot \hat{\mathbf{n}}_f d\Gamma $$


Similar, for the equations of motion of the elastic domain, the boundary integral enforces the continuity of traction, where
we use the fluid "stress" $\mathbf{T} = (\kappa \nabla \cdot \mathbf{s}_f ) \mathbf{I} = (- p^\ast) \mathbf{I}$
with the pressure $p^\ast$ as defined above:

$$ \int_\Gamma \mathbf{w} \cdot \mathbf{T}_s \cdot \hat{\mathbf{n}}_s d\Gamma = \int_\Gamma \mathbf{w} \cdot \left( -p^\ast \mathbf{I} \right) \cdot \hat{\mathbf{n}}_s d\Gamma $$

With the outward normal to the solid domain $\hat{\mathbf{n}}_s = -\hat{\mathbf{n}}_f$ (where $\hat{\mathbf{n}}_f$ points outwards of the acoustic domain):

$$ \int_\Gamma \mathbf{w} \cdot \left( -p^\ast \mathbf{I} \right) \cdot \hat{\mathbf{n}}_s d\Gamma = \int_\Gamma p^\ast \mathbf{w} \cdot \hat{\mathbf{n}}_f d\Gamma = \int_\Gamma \left( -\partial_t^2 \chi + \nabla \chi \cdot \mathbf{g} \right) \mathbf{w} \cdot \hat{\mathbf{n}}_f d\Gamma $$


Note that continuity only implies that the displacement in normal direction on the interface must be the same for fluid and solid regions.


In SPECFEM3D Globe, we strictly apply the quasi-hydrostatic approximation and as a consequence the normal $\hat{\mathbf{n}}$ of the CMB and ICB interface aligns with vector $\mathbf{g}$.
This simplifies the coupling implementation by setting $\mathbf{g} = -g \hat{\mathbf{n}}$ and replacing term
$\nabla \chi \cdot \mathbf{g} = - g \nabla \chi \cdot \hat{\mathbf{n}} = -g \rho (\mathbf{s}_f \cdot \hat{\mathbf{n}}) = - g \rho (\mathbf{s}_s \cdot \hat{\mathbf{n}})$.

In SPECFEM3D Cartesian, we use the hydrostatic approximation as well and are strict in the alignment of $\mathbf{g}$ and the interface normal $\hat{\mathbf{n}}$ for elastic domains to simplify the surface integrals in the weak form. For fluid domains however, we allow $\mathbf{g}$ and $\hat{\mathbf{n}}$ to be oriented independently because we fix the direction of $\mathbf{g}$ to be vertical, but want to allow for topographic interface surfaces. The free surface of a fluid at rest would physically align to a geopotential level surface, and thus the collinearity of $\mathbf{g}$ and the surface normal would be given. For a more general interface with topography, such as the ocean bottom, the interface normal $\hat{\mathbf{n}}$ is not parallel to $\mathbf{g}$,
and thus we must compute the original $\nabla \chi \cdot \mathbf{g}$ terms to account for tangential displacement contributions.


> [!NOTE]
> For the surface integrals, the normal has to point outwards of the domain.
> That is, for the boundary integral of the acoustic equation the surface normal $\hat{\mathbf{n}}_f$ must point outwards of the acoustic domain,
> whereas for the boundary integral of the elastic equation the surface normal $\hat{\mathbf{n}}_s$ must point outwards of the elastic domain (i.e., $\hat{\mathbf{n}}_s = -\hat{\mathbf{n}}_f$).
>
> In the SPECFEM3D Cartesian implementation, we only store a single normal $\hat{\mathbf{n}}$ on the fluid-solid interface with the convention of pointing outwards of the acoustic domain (i.e., $\hat{\mathbf{n}} = \hat{\mathbf{n}}_f$).
> Thus, the traction on the solid boundary is $\mathbf{T}_s \cdot \hat{\mathbf{n}}_s = - p^\ast \hat{\mathbf{n}}_s = p^\ast \hat{\mathbf{n}}_f = (-\partial_t^2 \chi + \nabla \chi \cdot \mathbf{g}) \hat{\mathbf{n}}_f$ (see for example the routine `compute_coupling_viscoelastic_ac` for how this is implemented).



##### Summary

SPECFEM3D Cartesian currently implements for acoustic domains (fluids) with gravity:

| Parameter | Formulation |
| :--- | :--- |
| **Scalar Potential Equation** | $$ \frac{1}{\kappa} \partial_t^2 \chi = \nabla \cdot \left( \frac{1}{\rho} \nabla \chi \right) + \frac{1}{\kappa} \nabla \chi \cdot \mathbf{g} $$ |
| **Displacement Definition** | $$ \mathbf{s} = \frac{1}{\rho} \nabla \chi $$ |
| **Pressure Formulation** | total pressure $$ p = - \partial_t^2 \chi $$ |
| **Coupling Terms** | • fluid-solid: continuity of normal displacement $$ \frac{1}{\rho_{f}} \nabla \chi \cdot \hat{\mathbf{n}}_f = \mathbf{s}_s \cdot \hat{\mathbf{n}}_f $$ |
|                    | • solid-fluid: continuity of traction $$ \mathbf{w} \cdot \mathbf{T}_s \cdot \hat{\mathbf{n}}_s = - p^\ast \mathbf{w} \cdot \hat{\mathbf{n}}_s = \left( - \partial_t^2 \chi + \nabla \chi \cdot \mathbf{g} \right) \mathbf{w} \cdot \hat{\mathbf{n}}_f $$ |
| **Free-surface condition** | hydrostatic restoring pressure $$ p = \rho g \eta $$ |



## Appendix

### Full buoyancy terms

In case we want to keep all the buoyancy terms of the initial equations of motion, we will have to enlarge our potential definition.
Following Chaljub & Valette (2004), what we will find is that we need to introduce a second potential
and remove the $\frac{1}{\rho}$ factor from our first potential definition to simplify the equations.

Additionally, we will then further assume that $\nabla \rho$ and $\mathbf{g}$ are collinear.
This usually holds for a fluid in hydrostatic equilibrium when density is only a function of the geopotential (e.g., barotropic, vertically stratified fluids).
However, hydrostatic equilibrium in general doesn't imply that $\nabla \rho$ must be parallel to $\mathbf{g}$ (e.g., in case of ocean fronts, tilted thermoclines).

Let's start with our initial equations of motion for a fluid under the Cowling approximation:

$$ \rho \partial_t^2 \mathbf{s} = \nabla \left( \kappa \nabla \cdot \mathbf{s} + \rho \mathbf{s} \cdot \mathbf{g} \right) - \nabla \cdot (\rho \mathbf{s}) \mathbf{g} $$

It will be handy later for the potentials to first move $\rho$ on the left-hand side to the right-hand side of the equation:

$$ \partial_t^2 \mathbf{s} = \frac{1}{\rho} \nabla \left( \kappa \nabla \cdot \mathbf{s} + \rho \mathbf{s} \cdot \mathbf{g} \right) - \frac{1}{\rho} \nabla \cdot (\rho \mathbf{s}) \mathbf{g} $$

Consider the right-hand side terms one by one and rewrite them, using $\nabla(\frac{1}{\rho}) = - \frac{\nabla \rho}{\rho^2}$
and the definition of sound wave speed $c^2 = \frac{\kappa}{\rho}$:

$$ \frac{1}{\rho} \nabla \left( \kappa \nabla \cdot \mathbf{s} \right) = \nabla( \frac{\kappa}{\rho} \nabla \cdot \mathbf{s} ) - (\kappa \nabla \cdot \mathbf{s}) \nabla(\frac{1}{\rho}) = \nabla( c^2 \nabla \cdot \mathbf{s} ) + c^2 (\nabla \cdot \mathbf{s}) \frac{\nabla \rho}{\rho} $$

$$ \frac{1}{\rho} \nabla \left( \rho \mathbf{s} \cdot \mathbf{g} \right) = \nabla (\mathbf{s} \cdot \mathbf{g}) + \frac{1}{\rho} (\mathbf{s} \cdot \mathbf{g}) \nabla \rho $$

$$ \frac{1}{\rho} \nabla \cdot (\rho \mathbf{s}) \mathbf{g} = (\nabla \cdot \mathbf{s}) \mathbf{g} + \frac{1}{\rho}(\mathbf{s} \cdot \nabla \rho) \mathbf{g} $$

With these contributions, we find:

$$ \partial_t^2 \mathbf{s} = \nabla \left( c^2 \nabla \cdot \mathbf{s} + \mathbf{s} \cdot \mathbf{g} \right)
                            + c^2 (\nabla \cdot \mathbf{s}) \frac{\nabla \rho}{\rho} - (\nabla \cdot \mathbf{s}) \mathbf{g}
                            + \frac{1}{\rho}(\mathbf{s} \cdot \mathbf{g}) \nabla \rho - \frac{1}{\rho} (\mathbf{s} \cdot \nabla \rho) \mathbf{g} $$

Note that the last two terms can be written as vector cross products:

$$ \frac{1}{\rho}(\mathbf{s} \cdot \mathbf{g}) \nabla \rho - \frac{1}{\rho} (\mathbf{s} \cdot \nabla \rho) \mathbf{g} = \frac{1}{\rho} \left( \mathbf{s} \times (\nabla \rho \times \mathbf{g}) \right) $$

If we assume that $\nabla \rho$ is parallel to $\mathbf{g}$, then the cross product $\nabla \rho \times \mathbf{g}$
equals to zero and these two last terms cancel out. This will simplify our next steps.


#### Approximation for fluid domains with collinear $\nabla \rho$ and $\mathbf{g}$

For a barotropic or vertically stratified fluid, we can assume that the density gradient and gravitational acceleration are collinear.
The corresponding equations of motion becomes:

$$ \partial_t^2 \mathbf{s} = \nabla \left( c^2 \nabla \cdot \mathbf{s} + \mathbf{s} \cdot \mathbf{g} \right)
                            + c^2 (\nabla \cdot \mathbf{s}) \left[ \frac{\nabla \rho}{\rho} - \frac{1}{c^2} \mathbf{g} \right] $$

This is the same equation as in Chaljub & Valette (2004), equation (4).
We define a new vector $\hat{\mathbf{s}} = \left[ \frac{\nabla \rho}{\rho} - \frac{1}{c^2} \mathbf{g} \right] $ which is time-independent.

This relates to the Brunt-Väisälä frequency, which can be written as:

$$ N^2 = \left( \frac{\nabla \rho}{\rho} - \frac{1}{c^2} \mathbf{g} \right) \cdot \mathbf{g} = \hat{\mathbf{s}} \cdot \mathbf{g} $$

Using two scalar potentials $\chi$ and $\xi$, we define now:

$$ \mathbf{s} = \nabla \chi + \xi \hat{\mathbf{s}} $$

Substituting in the above equations of motion leads to:

$$ \nabla \partial_t^2 \chi + \partial_t^2 \xi \hat{\mathbf{s}} = \nabla \left( c^2 \nabla \cdot (\nabla \chi + \xi \hat{\mathbf{s}}) + \nabla \chi \cdot \mathbf{g} + \xi N^2 \right)
                            + c^2 \nabla \cdot (\nabla \chi + \xi \hat{\mathbf{s}}) \hat{\mathbf{s}} $$

Comparing the gradient terms and terms with $\hat{\mathbf{s}}$ on both sides, we see the two coupled equations for the potentials:

$$ \partial_t^2 \xi = c^2 \nabla \cdot (\nabla \chi + \xi \hat{\mathbf{s}}) $$

$$ \partial_t^2 \chi = \partial_t^2 \xi + \nabla \chi \cdot \mathbf{g} + \xi N^2 $$

The implementation here requires two coupled equations for the potentials $\chi$ and $\xi$.
It might be interesting in future to implement this more general two-potential approach.


Note that writing out the sound wave speed in the first potential equation and moving $c^2$ over to the left-hand side will give:

$$ \frac{\rho}{\kappa} \partial_t^2 \xi = \nabla \cdot (\nabla \chi) + \nabla \cdot ( \xi \hat{\mathbf{s}}) $$


> [!NOTE]
> Theoretically, it would be possible to implement the fluid as an elastic with zero shear modulus $\mu$ and discretize the
> fluid displacement directly, instead of using a potential formulation.
> This would allow to directly implement the general equations of motions for a fluid under gravity.
> Unfortunately, as explained in Chaljub & Valette (2004) and references therein, the numerical discretization of the elastic wave operator
> leads to spurious zero-energy modes (since a medium with $\mu = 0$ has no restoring force to rotational deformation).
> Therefore, to avoid these issues we will need to adopt such a two potential approach as outlined above.


#### Neutral stratification ($N = 0$)

This assumption is made in the SPECFEM3D Globe code as described in Komatitsch & Tromp (2002).
In case we assume a Brunt-Väisälä frequency of zero, i.e., assume a stably stratified fluid as done for the fluid outer core,
the condition $N = 0$ leads to:

$$ \nabla \rho = \frac{\rho^2}{\kappa} \mathbf{g} $$

And for the case that the gravitational acceleration $\mathbf{g}$ is non-zero, the previously defined vector $\hat{\mathbf{s}}$ must vanish.
This means that the potential definition of displacement $\mathbf{s}$ simplifies to:

$$ \mathbf{s} = \nabla \chi $$

and the scalar potential equation becomes:

$$ \partial_t^2 \chi = c^2 \nabla \cdot \nabla \chi + \nabla \chi \cdot \mathbf{g} $$

or using $\nabla \cdot \nabla \chi = \nabla^2 \chi$ gives:

$$ \partial_t^2 \chi = c^2 \nabla^2 \chi + \nabla \chi \cdot \mathbf{g} $$

As usual, moving $c^2$ to the left-hand side would lead to:

$$ \frac{\rho}{\kappa} \partial_t^2 \chi = \nabla \cdot \left( \nabla \chi \right) + \frac{\rho}{\kappa} \nabla \chi \cdot \mathbf{g} $$

Thus, the condition $N = 0$ together with the assumption of collinear $\nabla \rho$ and $\mathbf{g}$ leads to equations of motion
that can be solved with a single potential approach. This is implemented in SPECFEM3D Globe.


> [!NOTE]
> The implementation in SPECFEM3D Globe deviates slightly from the explanations in the paper by Komatitsch & Tromp (2002).
> In their paper, they use a velocity potential definition $\partial_t \mathbf{s} = \nabla \chi$ (ignoring here the additional vector $\mathbf{u}$ added for rotation) for the gravity case, and find:
> $$ \frac{\rho}{\kappa} \partial_t^2 \chi = \nabla \cdot \left( \nabla \chi \right) + \frac{\rho}{\kappa} \nabla \chi \cdot \mathbf{g} $$
>
> Although the potential equation is the same in both cases for a displacement potential $\mathbf{s} = \nabla \chi$ as well as for a
> velocity potential $\partial_t \mathbf{s} = \nabla \chi$, the implementation uses a formulation for
> pressure $p = - \kappa \nabla \cdot \mathbf{s} = - \rho \partial_t^2 \chi + \rho \mathbf{g} \cdot \mathbf{s}$.
> This derives from the displacement potential definition and not the velocity potential shown in the paper, which would lead to
> pressure $p = - \rho \partial_t \chi + \rho \mathbf{g} \cdot \mathbf{s}$.
> The displacement potential also leads to a fully explicit time marching scheme as shown by Chaljub (2004).
>
> As an additional side note, the SPECFEM3D Globe also uses a different implementation for the no-gravity case.
> As commented in the source code files, it then uses a potential definition
> $\mathbf{s} = \nabla \chi + \chi \nabla \text{ln} \rho = \frac{1}{\rho} \nabla (\rho \chi)$ and a potential equation
> $$ \frac{\rho}{\kappa} \partial_t^2 \chi = \nabla \cdot \left( \nabla \chi + \chi \nabla \text{ln} \rho \right) $$
> with pressure $p = - \rho \partial_t^2 \chi$.
> This is different to the implementation in SPECFEM3D Cartesian, where we use a potential $\mathbf{s} = \frac{1}{\rho} \nabla \chi$
> as outlined in the paper by Peter et al. (2011).



*Why don't we use this same assumption of stably stratified fluids with $N = 0$ condition in SPECFEM3D Cartesian?*


The main reason is to allow for more flexible modeling. In particular, notice that for a constant density fluid,
the Brunt-Väisälä frequency is strictly negative since:

$$ N^2 = \left[ \frac{\nabla \rho}{\rho} - \frac{1}{c^2} \mathbf{g} \right] \cdot \mathbf{g} = - \frac{1}{c^2} \, \| \mathbf{g} \|^2 < 0 $$

and the assumption would not hold anymore. A fluid with $N^2 < 0$ is convectively unstable.

That is, for a fluid with constant density properties, moving a fluid parcel
for example slightly downward due to the passing of the seismic wave, the fluid parcel compresses adiabatically to match the
higher ambient pressure, thus gets a slightly higher density. However, the surrounding fluid still has the constant density.
So, the parcel ends up denser than its surroundings and thus keeps sinking, instead of returning to its equilibrium position.
This would lead to spurious effects, for example when modeling coupled earthquake-tsunami simulations with a constant sea water layer on top.




## References

* Chaljub, E. and Valette, B. (2004),
  Spectral element modelling of three-dimensional wave propagation in a self-gravitating Earth with an arbitrarily stratified outer core.
  Geophys. J. Int., 158: 131-141.
  [doi: 10.1111/j.1365-246X.2004.02267.x](https://doi.org/10.1111/j.1365-246X.2004.02267.x)

* Komatitsch, D., and Tromp, J. (2002),
  Spectral-element simulations of global seismic wave propagation — II. Three-dimensional models, oceans, rotation and self-gravitation.
  Geophys. J. Int., 150: 303-318.
  [doi: 10.1046/j.1365-246X.2002.01716.x](https://doi.org/10.1046/j.1365-246X.2002.01716.x)

* Komatitsch, D., Tsuboi, S. and Tromp, J. (2005),
  The Spectral-Element Method in Seismology.
  In Seismic Earth: Array Analysis of Broadband Seismograms (eds A. Levander and G. Nolet).
  [doi: 10.1029/157GM13](https://doi.org/10.1029/157GM13)

* Peter, D., Komatitsch, D., Luo, Y., Martin, R., Le Goff, N., Casarotti, E., Le Loher, P., Magnoni, F.,
  Liu, Q., Blitz, C., Nissen-Meyer, T., Basini, P. and Tromp, J. (2011),
  Forward and adjoint simulations of seismic wave propagation on fully unstructured hexahedral meshes.
  Geophys. J. Int., 186: 721-739.
  [doi: 10.1111/j.1365-246X.2011.05044.x](https://doi.org/10.1111/j.1365-246X.2011.05044.x)

* Hou, X., Zhang, L., Xu, Y. (2026),
  Spectral-element simulation of the earthquake–tsunami coupling and bathymetry effects on oceanic wavefields,
  Geophys. J. Int., 246: 1-22.
  [doi: 10.1093/gji/ggag228](https://doi.org/10.1093/gji/ggag228)
