% Full iterative solver 
function [c, energy] = tomAlgo(c0, T_star, delta, epsilon, kmax, dx, fixed_pts)
[I,J] = size(c0);
c = c0;
dy = dx;
energy = [];

% Fix any points of T field
solver = eikonalSolver(c, dx, 3000, 1e-6);
for idx = 1:size(fixed_pts, 1)
    val = fixed_pts(idx, 1);
    i = fixed_pts(idx, 2); % Not used in the addFixedPt call
    j = fixed_pts(idx, 3);
    solver.addFixedPt(val,i,j);
end

for k = 1:kmax

    solver.updateC(c);
	T = solver.solve();
    energy(end+1) = EnergyFun(T, T_star, dx, dy);
    if mod(k, 10) == 0
       disp(k)
       disp(energy(k))
    end
    if k>1
        if energy(k) < delta || energy(k)>energy(k-1)
            break
        end
    end
    
    cstar = cStarSolver(T, T_star, dx, I, J, c);
    c = c + epsilon * cstar;
    
end
