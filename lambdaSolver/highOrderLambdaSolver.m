classdef highOrderLambdaSolver < lambdaSolver
    % This is a higher order implementation of the adjoint state variable
    % solver.
    properties
        c
    end
    
    methods
        function obj = highOrderLambdaSolver(c, T, T_star, dx, maxIter, tol)
            
            obj@lambdaSolver(T, T_star, dx, maxIter, tol)
            obj.c = c;
        end
        
        function updatec(obj, c)
            obj.c = c;
        end
        
        function updateT_star(obj, T_star)
            obj.T_star = T_star;
        end
        
        function [lambda, error] = solve(obj)

            vareps = 1e-6;
            G = obj.T.^2;
            laplace_G = del2(G, obj.dx, obj.dx);

            %% alphax, alphay
            [Gx, Gy] = gradient(G, obj.dx, obj.dx);
            alphax = max(max( abs(laplace_G-2./obj.c.^2)*h/2 + abs(Gx) ));
            alphay = max(max( abs(laplace_G-2./obj.c.^2)*h/2 + abs(Gy) ));

            %% boundary condition and initialization
            [lambda,~] = solve@lambdaSolver(obj, obj.T_star);
            lambda = [0, lambda(1, :), 0; lambda(:, 1), lambda, lambda(:, end); 0, lambda(end, :), 0];  % ghost point


            %% fast sweeping
            interOrder = {
            [2, 1, obj.I-1, 2, 1, obj.J-1],...
            [2, 1, obj.I-1, obj.J-1, -1, 2],...
            [obj.I-1, -1, 2, 2, 1, obj.J-1],...
            [obj.I-1, -1, 2, obj.J-1, -1, 2]
            };

            error = zeros(obj.maxIter, 1);
            for k = 1: obj.maxIter

                lambda_temp = lambda;
                order = interOrder{cast(mod(k-1, 4), "uint8") + 1};
                for i = order(1): order(2): order(3)
                    for j = order(4): order(5): order(6)

                        it = i+1;
                        jt = j+1;
                        [lambdax_minus, lambdax_plus] = WENO(lambda(it-2, jt), lambda(it-1, jt), lambda(it, jt), lambda(it+1, jt), lambda(it+2, jt), h);
                        [lambday_minus, lambday_plus] = WENO(lambda(it, jt-2), lambda(it, jt-1), lambda(it, jt), lambda(it, jt+1), lambda(it, jt+2), h); 
                        lambda(it, jt) = (h/(alphax + alphay)) * (  - (lambdax_minus+lambdax_plus)*(Gx(i, j)) / (2) - (lambday_minus+lambday_plus)...
                            *(Gy(i, j)) / (2) - lambda(it, jt)*(laplace_G(i, j) - 2/(obj.c(i, j)^2)) + alphax*(lambdax_plus-lambdax_minus)/2 + alphay*(lambday_plus-lambday_minus)/2) + lambda(it, jt);

                    end
                end

                error(k) = norm(lambda - lambda_temp)*h*h;
                if error(k) < obj.tol
                    break;
                end
            end

            lambda = lambda(2:end-1, 2:end-1);
        end
    end
end
            
