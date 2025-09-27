function cstar = cStarSolver(T, T_star, dx, I, J, c)

    % Call lambda_solver with T, T_star, dx, dy as inputs
    lambdaf = lambda_solver(T, T_star, dx, dx, I, J);
    % Call lambda_solver with T, T-1, dx, dy as inputs
    lambda1 = lambda_solver(T, T + 1, dx, dx, I, J);
    % Calculate beta as lambdaf / lambda1
    beta = lambdaf ./ lambda1;
    % Calculate cstar as -beta/c^3
    cstar = -beta ./ c.^3;

         niu = 1;
        cstar = c0Solver(zeros(I, J), cstar, dx, dx, niu);
        
end

