classdef FifthOrderWENO < eikonalSolver
    properties
        radius 
        xmax, xmin, ymax, ymin
    end
    
    methods % public methods
        function obj = FifthOrderWENO(params)
            % Constructor

            obj@eikonalSolver(params);
            obj.radius = params.radius;
            obj.xmin = params.xmin;
            obj.xmax = params.xmax;

            obj.ymin = params.ymin;
            obj.ymax = params.ymax;
        end

        function Phi = PhiWeno(~, a, b, c, d)

            vareps = 1e-6;
            
            IS0 = 13*(a-b)^2 + 3*(a-3*b)^2;
            IS1 = 13*(b-c)^2 + 3*(b+c)^2;
            IS2 = 13*(c-d)^2 + 3*(3*c-d)^2;
            
            alpha_0 = 1 / (vareps + IS0)^2;
            alpha_1 = 6 / (vareps + IS1)^2;
            alpha_2 = 3 / (vareps + IS2)^2;
            
            omega_0 = alpha_0 / (alpha_0 + alpha_1 + alpha_2);
            omega_2 = alpha_2 / (alpha_0 + alpha_1 + alpha_2);
            
            Phi = omega_0*(a-2*b+c)/3 + (omega_2-1/2)*(b-2*c+d)/6;
        end

        function [u_minus, u_plus] = WENO_5(obj, um3, um2, um1, u, up1, up2, up3, h)

            dp_um3 = um2 - um3;
            dp_um2 = um1 - um2;
            dp_um1 = u - um1;
            dp_u = up1 - u;
            dp_up1 = up2 - up1;
            dp_up2 = up3 - up2;
            
            dmdp_um2 = dp_um2 - dp_um3;
            dmdp_um1 = dp_um1 - dp_um2;
            dmdp_u = dp_u - dp_um1;
            dmdp_up1 = dp_up1 - dp_u;
            dmdp_up2 = dp_up2 - dp_up1;
            
            u_minus = (-dp_um2/h + 7*dp_um1/h + 7*dp_u/h - dp_up1/h) / 12 - obj.PhiWeno(dmdp_um2/h, dmdp_um1/h, dmdp_u/h, dmdp_up1/h);
            u_plus = (-dp_um2/h + 7*dp_um1/h + 7*dp_u/h - dp_up1/h) / 12 + obj.PhiWeno(dmdp_up2/h, dmdp_up1/h, dmdp_u/h, dmdp_um1/h);
        end

        function [fx, fy] = weno_gradient(obj, f)

            [I, J] = size(f);
            [fx, fy] = gradient(f, obj.dx, obj.dx);
            
            for i = 4:I-3
                for j = 4:J-3
                    
                    [fy_minus, fy_plus] = obj.WENO_5(f(i-3, j), f(i-2, j), f(i-1, j), f(i, j), f(i+1, j), f(i+2, j), f(i+3, j), obj.dx);
                    [fx_minus, fx_plus] = obj.WENO_5(f(i, j-3), f(i, j-2), f(i, j-1), f(i, j), f(i, j+1), f(i, j+2), f(i, j+3), obj.dx);
                    fx(i, j) = (fx_minus+fx_plus)/2;
                    fy(i, j) = (fy_minus+fy_plus)/2;
                    
                end
            end
        end


       
        function [T, converged] = solve(obj, c, src_loc)
            % Gauss-Seidel Solver for a 2D problem
            
            % Setup grid
            x = linspace(obj.xmin, obj.xmax, obj.nx);
            y = linspace(obj.ymin, obj.ymax, obj.ny);
            [X,Y] = meshgrid(x,y);
            
            fixed_pt_coor = [(src_loc(2)-1)*obj.dx+X(1, 1), (src_loc(3)-1)*obj.dx+Y(1, 1)];
            x0 = fixed_pt_coor(1);  y0 = fixed_pt_coor(2);
            xn = src_loc(3); yn = src_loc(2);

            % limits of neighborhood "box"
            xlim = [max(1, xn-obj.radius), min(obj.nx, xn+obj.radius)];
            ylim = [max(1, yn-obj.radius), min(obj.ny, yn+obj.radius)];

            % For initial guess, use parent solver's approximate solution
            [T,~] = solve@eikonalSolver(obj, c, src_loc);

%=========================== LOCAL BABICH EXPANSION =======================
            
            % Assign local neighborhood using expansion
            S = (1./c ).^2;
            [Sx, Sy]  = obj.weno_gradient(S);
            [Sxx, Sxy] = obj.weno_gradient(Sx);
            [Syx, Syy] = obj.weno_gradient(Sy);
            [Sxxx, Sxxy] = obj.weno_gradient(Sxx);
            [Syyx, Syyy] = obj.weno_gradient(Syy);

            S0 = S(xn, yn);
            S1 = Sx(xn, yn).*(X - x0) + Sy(xn, yn).*(Y - y0);
            S2 = 0.5*( (X- x0).^2.*Sxx(xn, yn) + (Y-y0).^2.*Syy(xn, yn) + (X- x0).*(Y-y0).*Syx(xn, yn) + (X-x0).*(Y-y0).*Sxy(xn, yn));
            S3 = ((X-x0).^3 .* Sxxx(xn, yn) + 3*(X-x0).*(Y-y0).^2 .* Syyx(xn, yn) + 3*(X-x0).^2.*(Y-y0) .* Sxxy(xn, yn) + (Y-y0).^3 .* Syyy(xn, yn))/6;
            
            [S1x, S1y] = obj.weno_gradient(S1);
            [S2x, S2y] = obj.weno_gradient(S2);

            r_square = (X-x0).^2 + (Y-y0).^2;
            T2 = S0 * r_square;
            T3 = 0.5*S1.*r_square;
            T4 = ( 16*S0.*S2 - r_square .* (S1x.^2+S1y.^2)) .* r_square / (48*S0);
            T5 = (r_square).^2.*(-2*S0*(S1x.*S2x + S1y.*S2y) + S1.*(S1x.^2 + S1y.^2)) / (96*S0^2) + r_square.*S3/4;

            T_taylor = T2 + T3 + T4 + T5;
            T_taylor(xn, yn) = 0;
            T(xlim(1):xlim(2), ylim(1):ylim(2)) = sqrt(T_taylor(xlim(1):xlim(2), ylim(1):ylim(2)));

%===============================5th ORDER WENO OUTSIDE NEIGHBORHOOD========
            
            %% initialization of tau_t
            tau_t = sqrt(T2);
            tau_t(xn, yn) = 0;
            dx_tau_t = sqrt(S0)*(X-x0)./sqrt(r_square); dy_tau_t = sqrt(S0)*(Y-y0)./sqrt(r_square);
            
            %% initialization of tau_b
            tau_b = T ./ tau_t;
            tau_b(xn, yn) = 1;
            
            %% fast sweeping
            p0=sqrt(S0)*(X-x0)./sqrt((X-x0).^2+(Y-y0).^2);
            q0=sqrt(S0)*(Y-y0)./sqrt((X-x0).^2+(Y-y0).^2);
            
            iterOrder = {
                [1, 1, obj.nx, 1, 1, obj.ny],...
                [1, 1, obj.nx, obj.ny, -1, 1],...
                [obj.nx, -1, 1, 1, 1, obj.ny],...
                [obj.nx, -1, 1, obj.ny, -1, 1]
            };
            
            converged=false;
            inter_erro = zeros(obj.maxIter, 1);
            for k = 1: obj.maxIter
                
                T_temp = T;
                order = iterOrder{cast(mod(k-1, 4), "uint8") + 1};
                

                tau_b = [0, 2*tau_b(1, :)-tau_b(2, :), 0; 2*tau_b(:, 1)-tau_b(:, 2), tau_b, 2*tau_b(:, end)-tau_b(:, end-1); 0, 2*tau_b(end, :)-tau_b(end-1, :), 0];
                
                % Sweep in different directions
                for i = order(1): order(2): order(3)
                    for j = order(4): order(5): order(6)  
                        
                        num = 1.2;
                        alphax = 1e-6 + num*(abs(tau_t(i, j)) + obj.dx*(abs(p0(i,j)+abs(q0(i,j)))));
                        alphay = 1e-6 + num*(abs(tau_t(i, j)) + obj.dx*(abs(p0(i,j)+abs(q0(i,j)))));
                            
                        it = i+3;
                        jt = j+3;
                        
                        % Only update outside neighborhood
                        if abs(i - xn)>obj.radius || abs(j - yn)>obj.radius
            
                            [tau_by_minus, tau_by_plus] = obj.WENO_5(tau_b(it-3, jt), tau_b(it-2, jt), tau_b(it-1, jt), tau_b(it, jt), tau_b(it+1, jt), tau_b(it+2, jt), tau_b(it+3, jt), obj.dx);
                            [tau_bx_minus, tau_bx_plus] = obj.WENO_5(tau_b(it, jt-3), tau_b(it, jt-2), tau_b(it, jt-1), tau_b(it, jt), tau_b(it, jt+1), tau_b(it, jt+2), tau_b(it, jt+3), obj.dx);
                           
                            tau_b(it, jt) = (obj.dx/(alphax + alphay)) * ( 1/c(i, j) - sqrt( ( tau_t(i, j)*(tau_bx_minus+tau_bx_plus)/2 + tau_b(it, jt)*dx_tau_t(i, j))^2 + ( tau_t(i, j)*(tau_by_minus+...
                                    tau_by_plus)/2 + tau_b(it, jt)*dy_tau_t(i, j))^2) + alphax*(tau_bx_plus-tau_bx_minus)/2 + alphay*(tau_by_plus-tau_by_minus)/2) + tau_b(it, jt);
            
                        end
                          
                    end
                end
                
                tau_b = tau_b(4:end-3, 4:end-3);
                T = tau_b .* tau_t;
                inter_erro(k) = max(max(abs(T(4:end-3, 4:end-3) - T_temp(4:end-3, 4:end-3))));
                if inter_erro(k) < obj.tol
                    converged=true;
                    break;
                end
            end
        end
    end 
end
