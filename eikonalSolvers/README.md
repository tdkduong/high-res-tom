## Eikonal Equation Solvers

This directory is dedicated to 2D solvers for the eikonal equation. To maximally enable additions of new solvers, we keep the requirements for solvers very simple.
The only two required methods for an eikonal solver class are a contructor and a ```solve()``` method. Their signatures must be maintained. We clarify these requirements next. 

### The Constructor

The constructor should be designed to take in a [Matlab struct](https://www.mathworks.com/help/matlab/ref/struct.html) as its only input to achieve maximal generality
and compatibility with the ```cSolver``` class. For example, the signature of the constructor for the basic eikonal solver is given by:
```
function obj = eikonalSolver(params)
```
where params is a struct of whatever arguments may be required to create the solver object. This is what the cSolver is expecting; it simply passes the struct
it recieves in the configuration file along to whichever eikonal solver class is specified. So long as the constructor takes in a single argument, the rest of the 
constructor can be designed however is desired. Using a struct enables arbitrary number/types of parameters.

### The Solve Method

As stated elsewhere, this project treats each ```solve()``` method as a mapping. In this case, the signature is:
```
function [T, converged] = solve(obj, c, src_loc)
```
which maps a velocity field and the location of the source point of a wave to the traveltime of that wave. 'converged' is a boolean and can be omitted if desired. 
Our solvers use handle classes and are designed to minimize array copying--we advise that new solvers follow this logic to avoid unnecessary overhead, 
especially considering that traveltime solves are often computed many times for different source locations on the same c field. See the following articles about [Matlab copy-on-write](https://www.mathworks.com/help/matlab/matlab_prog/avoid-unnecessary-copies-of-data.html), 
[OOP Programming in Matlab](https://www.mathworks.com/company/technical-articles/introduction-to-object-oriented-programming-in-matlab.html), [Handle Classes vs. Value Classes](https://www.mathworks.com/help/matlab/matlab_oop/comparing-handle-and-value-classes.html).





