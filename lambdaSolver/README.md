## Adjoint State Solvers

This directory is dedicated to 2D solvers for the adjoint stae variable. To maximally enable additions of new solvers, we keep the requirements for solvers very simple. 
Just like the eikonal solvers, the only two required methods for an eikonal solver class are a constructor and a ```solve()``` method. 
Their signatures (and only these function's signatures) must be maintained when contributing new adjoint state solvers. We clarify these requirements next.

### Constructors
The constructor should be designed to take in a Matlab struct as its only input to achieve maximal generality and compatibility with the cSolver class.
For example, the signature of the constructor for the basic adjoint state solver is given by:
```
function obj = lambdaSolver(params)
```
That's it! Here, params is a [Matlab struct](https://www.mathworks.com/help/matlab/ref/struct.html) that enables one to pass in an arbitrary number of 
parameters with various composite datatypes. This form is what the ```cSolver``` class is expecting, as it just passes along the params to the constructor. 
Using the params struct in the constructor enables a user to choose any number of parameters with different datatypes to control their solver. 

### The Solve Method

As stated elsewhere, this project treats each ```solve()``` method as a mapping. In this case, the signature is:
```
function [lambda, error] = solve(obj, T, T_star)
```
where the mapping is from the computed traveltime field (2D mesh) and the true traveltime field's boundary values (2D mesh, with true traveltime values on the boundary) 
to the adjoint state variable. Error tracks convergence and can be omitted. 

Note that a user can always create as many other methods, internal variables, and logic inside the class. The only requirement is that the above two function
signatures be maintained. Finally, for help desiging your own solvers, consult the following articles about: [Matlab copy-on-write](https://www.mathworks.com/help/matlab/matlab_prog/avoid-unnecessary-copies-of-data.html), 
[OOP Programming in Matlab](https://www.mathworks.com/company/technical-articles/introduction-to-object-oriented-programming-in-matlab.html), [Handle Classes vs. Value Classes](https://www.mathworks.com/help/matlab/matlab_oop/comparing-handle-and-value-classes.html).

