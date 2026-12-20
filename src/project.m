clc;
clear;
close all;

% =========================================================================
% PROJECT: Iterative Linear Solvers (Gauss-Jacobi vs. Gauss-Seidel)
% AUTHOR : Md Riyad Hassan (B.Sc. in Mathematics)
% PURPOSE: Validation (3x3 System) & Scalable Analysis (N x N 1D Poisson)
% =========================================================================

max_iter  = input('Maximum Number of Iterations (e.g., 10000): ');
tolerance = input('Enter tolerance (e.g., 1e-6): ');
N         = input('Enter matrix size N for 1D Poisson system (e.g., 50): ');

% =========================================================================
% PART 1: 3x3 VALIDATION SYSTEM (Analytical Verification)
%   4x + 2y +  z = 14   | Exact Solution: x = 2, y = 1, z = 2
%    x + 5y -  z = 10
%    x +  y + 8z = 20
% =========================================================================
fprintf('\n================ PART 1: 3x3 VALIDATION CASE ================\n'); %[output:23adc209]
A_val = [4 2 1; 1 5 -1; 1 1 8];
b_val = [14; 10; 20];
x_exact = [2; 1; 2];

[x_j_val, iter_j_val, err_j_val, t_j_val] = solve_jacobi(A_val, b_val, max_iter, tolerance);
[x_gs_val, iter_gs_val, err_gs_val, t_gs_val] = solve_gauss_seidel(A_val, b_val, max_iter, tolerance);

fprintf('Exact Solution          : x = %.8f, y = %.8f, z = %.8f\n', x_exact); %[output:98f72385]
fprintf('Jacobi Solution         : x = %.8f, y = %.8f, z = %.8f (Iter: %d, Time: %.4f ms)\n', ... %[output:group:761d7fb2] %[output:2f5c3f8b]
    x_j_val, iter_j_val, t_j_val); %[output:group:761d7fb2] %[output:2f5c3f8b]
fprintf('Gauss-Seidel Solution   : x = %.8f, y = %.8f, z = %.8f (Iter: %d, Time: %.4f ms)\n', ... %[output:group:1b64b17b] %[output:0e18f8af]
    x_gs_val, iter_gs_val, t_gs_val); %[output:group:1b64b17b] %[output:0e18f8af]

% =========================================================================
% PART 2: SCALABLE N x N SYSTEM (1D Poisson / Tridiagonal Discretization)
%   Main diagonal = 2, Sub/Super diagonals = -1
% =========================================================================
fprintf('\n=========== PART 2: SCALABLE 1D POISSON (N = %d) ===========\n', N); %[output:7524bea8]
A_N = 2*eye(N) - diag(ones(N-1,1), 1) - diag(ones(N-1,1), -1);
b_N = ones(N, 1);

[x_j_N, iter_j_N, err_j_N, t_j_N] = solve_jacobi(A_N, b_N, max_iter, tolerance);
[x_gs_N, iter_gs_N, err_gs_N, t_gs_N] = solve_gauss_seidel(A_N, b_N, max_iter, tolerance);

fprintf('Jacobi       : %d iterations | Final Error: %.3e | Runtime: %.4f ms\n', ... %[output:group:6cec1e98] %[output:89c071c3]
    iter_j_N, err_j_N(end), t_j_N); %[output:group:6cec1e98] %[output:89c071c3]
fprintf('Gauss-Seidel : %d iterations | Final Error: %.3e | Runtime: %.4f ms\n', ... %[output:group:7cd65129] %[output:747c41ba]
    iter_gs_N, err_gs_N(end), t_gs_N); %[output:group:7cd65129] %[output:747c41ba]
fprintf('Speedup Ratio: Gauss-Seidel took %.2f%% fewer iterations than Jacobi.\n', ... %[output:group:2d9bdce0] %[output:83e22856]
    100 * (iter_j_N - iter_gs_N) / iter_j_N); %[output:group:2d9bdce0] %[output:83e22856]

% =========================================================================
% PART 3: CONVERGENCE VISUALIZATION & AUTO-SAVE
% =========================================================================
figure('Color', 'w', 'Position', [100, 100, 950, 420]); %[output:60fb89ff]

% Subplot 1: 3x3 Validation
subplot(1, 2, 1); %[output:60fb89ff]
semilogy(1:iter_j_val, err_j_val, '-o', 'LineWidth', 1.5); %[output:60fb89ff]
hold on; %[output:60fb89ff]
semilogy(1:iter_gs_val, err_gs_val, '--s', 'LineWidth', 1.5); %[output:60fb89ff]
yline(tolerance, 'k:', 'Tolerance', 'LineWidth', 1.1); %[output:60fb89ff]
hold off; %[output:60fb89ff]
grid on; %[output:60fb89ff]
xlabel('Iteration'); %[output:60fb89ff]
ylabel('Max Step Error (log scale)'); %[output:60fb89ff]
title('3\times3 Validation System'); %[output:60fb89ff]
legend('Jacobi', 'Gauss-Seidel', 'Location', 'northeast'); %[output:60fb89ff]

% Subplot 2: Scalable N x N 1D Poisson
subplot(1, 2, 2); %[output:60fb89ff]
semilogy(1:iter_j_N, err_j_N, 'b-', 'LineWidth', 1.7); %[output:60fb89ff]
hold on; %[output:60fb89ff]
semilogy(1:iter_gs_N, err_gs_N, 'r--', 'LineWidth', 1.7); %[output:60fb89ff]
yline(tolerance, 'k:', 'Tolerance', 'LineWidth', 1.1); %[output:60fb89ff]
hold off; %[output:60fb89ff]
grid on; %[output:60fb89ff]
xlabel('Iteration'); %[output:60fb89ff]
ylabel('Max Step Error (log scale)'); %[output:60fb89ff]
title(sprintf('1D Poisson System (N = %d)', N)); %[output:60fb89ff]
legend('Jacobi', 'Gauss-Seidel', 'Location', 'northeast'); %[output:60fb89ff]

% Auto-save figure to results/ folder
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), projectRoot = pwd;
elseif endsWith(scriptDir, [filesep 'src']) || endsWith(scriptDir, '/src'), projectRoot = fileparts(scriptDir);
else, projectRoot = scriptDir;
end
resultsDir = fullfile(projectRoot, 'results');
if ~isfolder(resultsDir), mkdir(resultsDir); end
outPlot = fullfile(resultsDir, 'combined_convergence_analysis.png');
saveas(gcf, outPlot); %[output:60fb89ff]
fprintf('\nPlot saved automatically to: %s\n', outPlot); %[output:56061519]

% =========================================================================
% LOCAL SOLVER FUNCTIONS (Modular & Reusable)
% =========================================================================
function [x, iter, err_hist, runtime_ms] = solve_jacobi(A, b, max_iter, tol)
    n = length(b);
    x = zeros(n, 1);
    x_new = zeros(n, 1);
    err_hist = zeros(max_iter, 1);

    tic;
    iter = 0;
    for k = 1:max_iter
        iter = k;
        for i = 1:n
            sigma = A(i, :) * x - A(i, i) * x(i);
            x_new(i) = (b(i) - sigma) / A(i, i);
        end
        step_err = max(abs(x_new - x));
        err_hist(k) = step_err;
        x = x_new;

        if step_err < tol
            break;
        end
    end
    runtime_ms = toc * 1000;
    err_hist = err_hist(1:iter);
end

function [x, iter, err_hist, runtime_ms] = solve_gauss_seidel(A, b, max_iter, tol)
    n = length(b);
    x = zeros(n, 1);
    err_hist = zeros(max_iter, 1);

    tic;
    iter = 0;
    for k = 1:max_iter
        iter = k;
        x_old = x;
        for i = 1:n
            sigma = A(i, :) * x - A(i, i) * x(i);
            x(i) = (b(i) - sigma) / A(i, i);
        end
        step_err = max(abs(x - x_old));
        err_hist(k) = step_err;

        if step_err < tol
            break;
        end
    end
    runtime_ms = toc * 1000;
    err_hist = err_hist(1:iter);
end

