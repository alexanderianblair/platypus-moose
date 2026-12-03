## Projection

By default, the result is interpolated at the nodes of the L2 space of the auxvariable
(`projection = interpolation`). This is exact when the result lies in the space, but otherwise
misses its variation within each element: in a piecewise constant space, for instance, each
element takes the value at its centre.

With `projection = l2`, the result is instead projected in the $L^2$ sense, by solving the mass
system of each element. Its integral over every element is then preserved, which is what a density
needs, such as the time-averaged Joule heating density $\tfrac{1}{2} \sigma \vec E \cdot \vec E^*$ of
a time-harmonic field, or a force density: the auxvariable then carries the power, or the force,
however steeply it varies within an element, as it does across a skin depth thinner than the
elements. An L2 projection of a function varying steeply within an element can still overshoot,
or be negative, at points within it.

The quadrature rule of the L2 projection is of the order given by `quadrature_order`, or, by
default, of the sum of the orders of the target space, of each source (taken to be that of the
target space for a source that is not a variable) and of the element transformation, plus two for
the scalar coefficient. Give `quadrature_order` when a source, or the coefficient, is a function
of higher order. Either order is raised where needed to that integrating the element mass matrix
exactly, twice the order of the target space plus that of the element transformation, as a rule of
lower order can leave the mass matrix singular.
