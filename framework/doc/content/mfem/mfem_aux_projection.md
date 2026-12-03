## Projection

By default (`projection = interpolation`), the degrees of freedom of the auxvariable are set from
values of the result: in a nodal space, the result is interpolated at the nodes. This is exact
when the result lies in a space with a nodal basis, but otherwise misses its variation within each
element: in a piecewise constant space, for instance, each element takes the value at its centre.

With `projection = l2`, available when the auxvariable is in an L2 space (not L2Int, whose basis
does not contain the constants on non-affine elements), the result is instead projected in the
$L^2$ sense, by solving the mass system of each element. Its integral over every element is then
preserved, to the accuracy of the quadrature rule, which is what a density needs, such as the
time-averaged Joule heating density $\tfrac{1}{2} \sigma \vec E \cdot \vec E^*$ of a time-harmonic
field, or a force density: the auxvariable then carries the power, or the force, even where it
varies steeply within an element, as it does across a skin depth thinner than the elements,
provided the quadrature rule resolves that variation. An L2 projection of a function varying
steeply within an element can still overshoot, or be negative, at points within it.

By default, the order of the quadrature rule is the sum of the orders of the space of the
auxvariable, of the Jacobian determinant of the element transformation and of each factor of the
result: that of the space of a variable, or of a variable differentiated, zero for a constant, and
two for any other coefficient, such as a function or a material property. This integrates products
of variables and constants exactly on affine elements, and on non-affine ones too where the
variables are H1 or L2 (not L2Int) variables and are not differentiated. Otherwise the integral is
approximate: give `quadrature_order` high enough to resolve a coefficient that is far from
quadratic within an element, or that varies steeply in it. The order, given or not, is raised where
needed to twice the order of the space of the auxvariable plus that of the Jacobian determinant,
which integrates the element mass matrix exactly, as a rule of lower order can leave it singular.
