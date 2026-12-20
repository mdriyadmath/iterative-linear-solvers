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

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright"}
%---
%[output:23adc209]
%   data: {"dataType":"text","outputData":{"text":"\n================ PART 1: 3x3 VALIDATION CASE ================\n","truncated":false}}
%---
%[output:98f72385]
%   data: {"dataType":"text","outputData":{"text":"Exact Solution          : x = 2.00000000, y = 1.00000000, z = 2.00000000\n","truncated":false}}
%---
%[output:2f5c3f8b]
%   data: {"dataType":"text","outputData":{"text":"Jacobi Solution         : x = 2.00000025, y = 1.99999987, z = 1.99999999 (Iter: 15, Time: 1.3540 ms)\n","truncated":false}}
%---
%[output:0e18f8af]
%   data: {"dataType":"text","outputData":{"text":"Gauss-Seidel Solution   : x = 2.00000005, y = 1.99999999, z = 2.00000000 (Iter: 11, Time: 1.2330 ms)\n","truncated":false}}
%---
%[output:7524bea8]
%   data: {"dataType":"text","outputData":{"text":"\n=========== PART 2: SCALABLE 1D POISSON (N = 50) ===========\n","truncated":false}}
%---
%[output:89c071c3]
%   data: {"dataType":"text","outputData":{"text":"Jacobi       : 100 iterations | Final Error: 4.897e-01 | Runtime: 1.9960 ms\n","truncated":false}}
%---
%[output:747c41ba]
%   data: {"dataType":"text","outputData":{"text":"Gauss-Seidel : 100 iterations | Final Error: 8.594e-01 | Runtime: 1.5860 ms\n","truncated":false}}
%---
%[output:83e22856]
%   data: {"dataType":"text","outputData":{"text":"Speedup Ratio: Gauss-Seidel took 0.00% fewer iterations than Jacobi.\n","truncated":false}}
%---
%[output:60fb89ff]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAh0AAADvCAYAAABWpWbcAAAQAElEQVR4Aey9DdBld33f97tmCatJAK3GUiR5pewuKq3AjpEVQBQ1XBl71i\/1TvAUwlIngEvB9Xoq7LjzBJeOVrXTmjpjmw6riZjWesBjS4WM04FObcamukxFHEMUwWCkkAjtWshaRcpoZWOPRLLO5n7O83zv\/p\/\/nnPvuW\/nnnPvV\/N87+\/1\/\/Y9L\/rtOeee+20X\/J8ZMANmwAyYATNgBhpg4NvC\/5kBM2AGzIAZMAMrZGBzhnbRsTnb2is1A2bADJgBM7BSBlx0rJR+D24GzIAZMANVDNi\/fgy46Fi\/beoVmQEzYAbMgBloJQMuOmbcLEeOHIkcM3Y1tlk+BnZVA2KgKo6fOECfBPKA8tCB7CpJDqiKV\/nzNtigKn9ZfsbMsayx6JexkIYZqMeAs8xAdxlw0THDtqv6n0SVf4YhiiZV\/VX5i0Yd\/WjLmqrmUeWfl+5l9TvvvNzeDJgBM7AMBlx0TMmq\/ifx2GOPRYopu5mYPss4zIeO1RY9hfzKS2N1dNqBOrmLyGEssIi+6vSR8sO4gtoqLtuyeQbYBiAfGV8V8twyu6ot\/rL8Oj7agjq5bcxh7jmWOU\/GWmb\/dfpmDoBcJEAvAzFQFpvVR39lyPvLc9K4YqmvTbqLjim3Rv4\/orrN2RHy3DKfcmYdR+3rSMbPMa6dcvMc+ZF5TDaxHGks1cnDRgL0FPhSpDF0xVI99eGfBmyLNH9cX3lMdirVF75UT2382AJ2itQvHakcdEG+rkvWM8saaAdmaUubedrSvouoWnOVf941LqvfaealOZQd79P0s+xczTMdJ\/Vp\/qkvzV217qJjji3ARhXoRhsbvQzkyp\/q8lVJcgVyxo2jGPnkCrKr4nme7ElS\/Sovt\/GX+cb5iVWhrK8yH+3L\/GU+clOQA1IfvIHUN0nP+1B+lV9xZJ6T2+SA3I8NiO0gimePpHdV5muqWgfbKEdVbpm\/qm3d8dM+1Vfq64KutWr+kpq74rI3QTa9ZnEuKY7TeYyLKb+N0kVHQ1uFHYSh2GkAunzoqwJzEKadg9ZBuzp9KAdJGyG10YFiqRw3XhpL29CXkPrLdPJSP30KqV95xFK\/bMUVwxbkQ+JDAnSAnvaDD6R+9BTEwSRfGu+SnvIxy7zFjfqZpg+1LWtDfynyHMVSv3ypTOPoaUw6\/hyKSVbF8StHEt+0yLkY11cek51KjY8v1VMbP7aAnSL1S0cqB12QrwmpMatk2RzILfOX+dJtkepluW3zueiYY4uwsYG6mLTTpLmprvZVklyg+KRxlDdO0h8gh\/4A+ixQP7RNdWyAD6AzDkCfFeqL9qmOnWJcLM1LddqA1Ic+z5xpC+iHvgH6JNBGqMot66vMV9W+K\/5VrQn+yzgq85f50rZV8dSf6uPaluWV+eijzF\/mIzcFOSD1sR1A6puk530ov8qvODLPyW1yQO7HBsSE3JYfqVjZ2uRTDvnLBmMJs4y1ijnXnaeLjrpMjcnTBh6TUoTYiQpl+JHqQ7PWX91xlKcxJOXXYPiB7GVKxgHLHGORfcOVoH7T+RPDL5+k\/MRSHZscgG7UZyDnsX7L6TPZPinUQzoH4qm\/KqacXJIv5DHZiiPlk5xlfPoR1E+VJC+NMZ6Q+pVHLPXLVlwxbEE+JD4kQAfoaT\/4QOpHT0EcTPKl8bq6+tWcJrUjfxwmtU\/jdcdM27RZd9Ex5dZhBwBTNhvdV9eOSPtx\/RAD5C0Dad8X57SMkfY+U7DsseZZAZyAvA\/mnPvq2rQFaX7ZGGlcOu1yKGbZHANsg7LRUn+ql+WmPrY\/wEc7gJ6COMBHHKCnSH2pnuagj4sRLwNtQB7TnHJ\/HZu2gFz6BuiTQBuhKresrzJfVftF+zXfKjluPOYtKI9+pHdduuiYcQumO0Gqj+uOHUnxVJevTKZ9p3pZbupT\/2ojO81Br\/ITqwuNQX6qY6dYxFj0l46R6sQWgbzP3M7HqIrjB+SzdoBeF2pLPjpAN5bHANsox6JGo9+0L7YnSH11ctL8ZevMR9BY6ZyJ4ZdPUn5iqY5NDkDvErSOZc2d\/kHKSW6nsa7qLjpqbLk0Jd0J2PmA4mlMPsmyWJmvLJ8xQFlMvlkl\/QrT9pHOv04fykFWjUUMlMXHjZfGytrW8aV9MAdBbdM4vkk2OUD9ILHLQAwQS\/vFB3I\/ttE9Bti2IJ25tq98xIFsZJ6Db1lgLJD3n88pj4+zaQvSnLIx0rh02uVQrGnJPBhz0tzJGwf6yEGfIPevm+2iY4Ytys6UNyvz5TnT2mV9lvmm7Zf8sn7km2bHVxv6BLk9yaexytrRNkdZXpkvb1fXruqryj+u36o2qT\/V075yf26nudbHMzDtPja+t4tR9Ysn1bHLQA4gxvYE6CmIA3zEAXoZlEcs1bEXgbzP3M7HqIrjB+SzHoBeF2pLPjpAX1ek60v1dL2pP9XTnLbqcxQdbV1SM\/PiwEmxrFHTMdCnGYd8oaydYpLkVOl5DFtQGyQ+JEAXsFPgl40OZCNTGz0F8RRpDF0x9BRV\/jQHXXmpxD8O5JbF8efI89J4Gqvyk6MYulDXp\/x1lJyAcyx6nfCsPjWW7DQmXy7VBpnHZBMT5JNMx8hz0pjyp5VpH+ofqX7SOL5JNjmAPgTsMqTxtN8qf1kfy\/al81rkWGm\/6XoZQzFJfFU5xNoMFx1t3jqeW2sZyA\/41k7UExv9XMEiqUhP\/uq3zKcYsiqe+lOdNkLuz23yynz4Z0FVX1X+cWNUtUn9qZ72lftzO82dR1e\/HNd1+lF+ndxpcsr6zX25HcMBcp\/WkfuHqSv\/c9Gx8k3gCXSdgTYe2F3ntGr+cA3yOL4q5LllttqWxap8aiOZ55X55UtlVbtxObRJ4+j4UuADqQ8dH0AfB3JyjMsnRj4yB\/4c43LSWNou9aMrhi7U9Sm\/Spb1k+ZOiqe50+jqV7KsrWKSZTlt9bnoaOuW8bxazYAOdmSrJ+rJmYElMsC\/qMESh5i1a7drKQMuOlq6YTwtM2AGzECXGOh6Aa75d72I0vy1nrbtQy462rZFPB8zYAbMwLIYWHC\/\/I9NWHDXK+luHdbS9jW46FjJru1BzYAZMANmwAxsHgMrKTq4\/FOFzdsEXrEZ6A4DVcct\/u6s4pKZ2mEGzEBDDDRWdHBSEnT5p0wqB9kQB7WGYT7GkeI3ZMxDN3motaOXJKXbu+yYlS\/NK+lmZa50Xta7ue9u8nZb2YGzpIEbKTrYYXRiQo5bC3GBduNym45pXquWn\/3sZ0fvHlj1XGYZ3\/N\/bCXbb+rjaXiA0SbdxkNX5V+aR7vKxBUE0rmtUm\/zvu+5zXZcLpu3th1L8x6+jRQdHOSzTHTWdrOM5TZmwAxcysCsx+Cs7S6dgT1mwAysEwONFB3rRJjXsvEMmAAzYAbMgBmYkYGVFR1cMhKYOzrSMANmoN0McKwKzBQdaZgBM2AGJjGwkqKDkxSXX4EmiI5ftmXHGPB0N4IBjlGOVaAFo+OXbWkGzIAZqGKg8aKDkxMnqbIJ4SdeFrPPDJiB1TLAsckxWjYL\/MTLYvaZATNgBsRA40WHBt4Q6WWaATNgBsyAGTADuwy46NglwsIMmAEzYAbMgBlYLgONFx3FZdgjR0pXxeVZ4qXBDXTCRxne\/OY3d\/olXZ7\/8l7QtMzDhGOT\/bFsDPzEy2Kb5IOHcWjzvu+5zXZcLoK3TTpGGi86IJeTkw5MbOn4sY2LDMCJMdtLezaNt4t7zfI0ONXxyijS8WMbsZIXv8G\/0c3zxCqPmVWMvZKig4WWHSD4DTNgBtrNgI\/ddm8fz84MtJmBlRUdbSZl3NxOnz4dIM3JbWK5DxsQE7CBbCQ2QDfMwCwMsP+AtG1upzHrZsAMpAxYXyYDjRQdugRbVy5zwfP2ffjw4QBpP7lNLPdhA2ICNpCNxAboTeLxZ1+Ie7\/4VJy495E4duqhQn7oM2eanILHWhAD7D8g7S6309g4ve4xq7xxfTlmBsyAGWik6Ci7HDvO583SLAOff\/S5OHbXTqFB4fHA158rCpAPfeZ0vOYXfj+INzujKB6UXeaY\/E+yqv9xsao26+ofd5yWxdaVB68rYhIHyz5uxvU\/LjZp3o43y0AjRUezS\/Jo0zBAQfEjw4KDKx20u\/6K\/XHrKy5HLYCfOHmFYwM++J\/pBizTSzQDa8OAj9nubMqVFB1UpePQHfq6PVMKihP3PVIsgmJj6+jh+NIH3xCfOnFTPPvLt8Wnf\/KmIsaH8tCNzWVg3HFLbPOY8YrNgBmYhoHGiw5OTFSlgIkiBdlIY\/kMfOPZF4LCg5EoOLaOHkId4Y03XB6njt9Y2ORx66UwVvDBfiPkw8uPnCZGLm0AupDb8m+6hJf8WM3tTefI67\/IAPuLcNG7o8mP3PFc\/MQnXPRe1Mpi+C5mWGszA40XHePI4ATmnWccQxE83MnDngvB7lUORnzg0XPFw6N5v\/iJA57xyOOz2hQx9FkH7BPsGwK22qHLj8SuEyOHXNoAdHzGbAzkHM7Wy3q2Ggwibrut+7jzzvrbh+OJfULAVmt0+ZHYdWLkkEsbgI7P6BYDKy06vONMv7Pc+8WzxUOeXHWYF+n\/+Mf1pVmSPy5vmpj6rCPZT+rkkbOsXPo2LjIAzz7pX+RjnHbmTMRgEDEYRAwGEYNBxGAQMRhEDAYRg0HEYBAxGEQMBhGDQcRgEDEYRAwGEYNBxGAQMRhEDAYRg0HEYBAxGEQMBhGDQcRgEDEYRAwGEYNBxGAQMRhEDAYRg0HEYBAxGEQMBhGDQcRgEDEYRAwGEYNBxGAQMRhEDAYRg0HEYBAxGEQMBhGDQcRgEHHmzLhV7o2xf+z1VFvLyq0e0ZFVMrDSomOVC+\/q2Ncf2B88f7EIpBxU9Vcnp6rtOH\/abx2d\/8EJdfLbmeNZmYHNYUDHK3JzVu2VTmKg8aKDqtY74aTNUh3nIU8e9lwE9LwGo516+43FQ6R5v2nO1u6DpnnOLDYFCeMK4\/YJYuw3gtpYNssA\/LMtmh21+6O9610RFy50H\/fcs3dbjNsXiLG\/CHtb2tpkBhovOiCbHZGdMtWxATH8xvIZOP7aq4urJozE12J5XgQdcCsFm2c2sCkSyEdfNKbpj31kXP6k+Li2jk1mgONTHEvHBtiTe3DGpjHAvjFuzZPi49o61j0GVlJ0QFN6gkIXiBnNMcAVDo3Gg6K8DIw3kiKxiVFwpHn4Fg22PycfAVtjoJf5iacxcrDxA3R8AjZ+QX5kHlOO5aUMpFyhC5dm2rPODLDdOXYEbK0XvcxPPI2Rg40foOMTsPEL8iPzmHIs283AyoqOdtPShtk1Mwe+Fpu+j4MrHLyRVKNTcHBbhTz5liU5iQj5GKkfPY1jC6kfXX4ktoCdQn4kfqRhBszAeAY4VoQ8M\/Wjp3FsIfWjy4\/EFrBTyI\/EjzTaz8BKig6q1DJqqvxlufYtjgEKCl4GRnEBeCMpt1J4noPnNdAXN5p76jIDVcdolb\/La\/XczYAZWDwDPWJv3AAAEABJREFUjRcdnJyqqlL8xMct07HlMbB19FAAHlal4HCxsTyuu9gzxybHaNnc8RMvi9lnBsyAGRADjRcdGtjSDJgBM2AGzIAZ6CQDM0\/aRcfM1LmhGTADZsAMmAEzMA0DjRcd4y7DcnmW+DQLcO58DJx\/5ky88NXBRMw3ynSt2Q9STNe6mex0ftLrjkx+Ve64WNqmbl7aZl6dY7NqXPzE5x3D7bvJANs\/RRtXkc5Pet15kl+VuydWlTT0180bpq71X+NFB2xycmID5MBP3GiOgfNPn4knT942ERQmTcyKfYL9IAW+JsauOwbzSecnHX+dPsivk9fGHObOOnPgb+N8PaflM8C+wPZPgW\/5I9cfgfmk85OOv04v5NfJc85kBlZSdDAtNmIO\/MZqGLjs1f048LaTlwB\/UzPiBMA+kY+Hj1jut70aBtgeOVYzE4+6agY4LtkX8nngI7brtzADIwZWVnSMZtAx5fTp0wHSaec2sdyHDYgJ2EA2EhugN4n9FB1vvSMOZMDf5DyqxuIklsY4oQm5f5Jd1o428iOxp8U8c6waE79Qdz7sPyDNz+00Zt0MLIOBeY6HdD7a\/5GpHx2fgD0t5pkj45aNh18oi2+6byVFBxskJR5bSP1t1A8fPhwgnVtuE8t92ICYgA1kI7EBehm+OdiOuihrn\/uef\/hzhYvbJ2X9cvuFhG8OPoaYiG\/WnN\/EjsYksK9wshCwx6SPQuSpDRJbQXR8ArZiuSSHuJDHsYmRJ2Djz4G\/KieNkYOdty+z2X9AGsvtNDaNns8BW5imn43KHQwi3v3uS1Hlq0tOVfsqf91+ySvrY3ubyExgH2EfFrDrdESe2iCx1Q4dn4CtWC7JIS7kcWxi5AnY+HPgr8pJY+Rg5+033W686GAjsDFEvGx8AFsxy0sZOPeJO+OZU++uhUtbX+o594mThfP5rw5K+6SIIEESfRzqzo0HWMf1Q4x9IQU+wH6CnBfj+hkXY1ziguaIfx7Q3zztl92WdaZzlI0PYC97Dp3s\/8yZiO3tiO3tiO3tiO3tiO3tiO3tiO3tiO3tiO3tiO3tiO3t+kvc3o7Y3o7Y3o7Y3o7Y3o7Y3o7Y3o7Y3o7Y3o7Y3o7Y3o7Y3q7fL5nb2xHb2xHb2xHb2xHb2xGf2\/kHCuEqsA+kUB77h\/R55Lh+xsUYk7igOeKfB\/Q3T\/tNbNt40bGJJHvNszHAAS3kPeikgcxjVTZ9kS+keVUx5SLT\/FSnLchzsIU0fxpd7ZHTtOtwrqfeYQY4DoR8GezDQh6rsulLbZBpXlWMPCHNT3XaAvJSP7aQ+qfR1R45TbtNyXXR0bEtfe2d98f1d52uhTpLu\/LEPUXaS\/vvKu2Th0tJUB76ONSd274rD43rZmyMg5kThjA2OQuqDZJ+0jA+QTHZSOUqJrtK0iZFVd44f9oefVyuY9UM5M+0YIO0BTZYlG\/UT78fcf\/99TFqOEGZpk9yJ3S3J0x+jjvu2JMyjcExw\/4rTNNWbZD0k7bFJygmG6lcxWRXSdqkqMob50\/bo4\/LTWPseyD3pfY66C46OrYV+Z91XdRZ2ot3\/+fP7Y5vDj4WOXjWg36Uhz4O88yNA7Ts5ICPWNm4xMr8Zb5xueNiZX1N65u7\/+GAi+hj2M1G\/uXPtGCDlAxssCjfqJ9DhyL6\/Yh+P6Lfj+j3I\/r9iH4\/ot+P6Pcj+v2Ifj+i3x81m6j0+xH9fkS\/H9HvR\/T7Ef1+RL8f0e9H9PsR\/X5Evx\/R70\/sbk9Cvx\/R70f0+xH9fkS\/H3Ho0J4UDI7Lsv0SHzFychDLfVX2uNxxsar+pvEvov9p+mDfA+kcczuNdVVvvOhgR2RDCNgiD19qy2+5fAZ4poPnO3LgX\/7oF0dg+7MfpMB3MSMCW3H0qhg542JpW3TyBey0baoTU14q8SsPvSqmHGSeh0\/IY9iKrUIyftWa8BNfxbw85moZYLuz\/VPgS2eFrTh6VYyccbG0LTr5AnbaNtWJKS+V+JWHXhVTDjLPwyfkMWzFLHcYaLzoYFg2hIAt4JNu2QwDfCX22pP3xyTsu+rSf+Usa4bsBynKxtmNFyH0Qtn9wE6x6y5ElZ\/guBjxFGmu9DSOLj8SWyiz8QnKQ8qHxBZyW\/5lS8YV0rHwpbb1zWKA7Z+ibPWKE0NHCtgp5EdW+SfFiKdI+5GextHlR2ILZTY+QXlI+ZDYQm7Lv2lyJUXHppHc9vVSeEwCt03avg7PzwyYATNgBtrNgIuOdm+f2WbnVmbADJgBM2AGWsiAi44WbhRPyQyYATNgBszAOjKwSUXHOm4\/r8kMmAEzYAbMQGcYcNEx3FTpE8tDs1V\/6dysHwlzUM1Bq3bcDZ6M99HqfdTcXMrNph0q3xYNr7juTtfUtJgPTxUL2E2NPWkczSmXn\/3sZ4uvjab+3\/n4XfF7N5+eiF9\/\/fPxX3z\/2+IVP\/jfx0d\/9Zfj4U\/\/2gjY+J\/7W\/9n\/IP\/659eMkY63jx62fzn6a\/ptm2e\/6R9ap44x0YdzDNG19tO2hfbvO94bo\/NdM5bBG9d3++nmX\/jVzo4KJkgMkfq5+SGPS2q2uFPMW2\/bc9\/5a0\/EOdv\/+1431W\/Uoo7r9gqlnDN+afijmc\/FHc\/\/dNx5NffEk+evG0EbPw3f+vL8cCj54p8f5gBMcDxio7Mkfo5zrANM2AG6jOwKZmNFx2ckDhhlRGMnzixVMeuA7XNc\/HTXwp8eV7XbQqP3z31\/vi+Y3+rwGWvelO88taj8ePvenuc++t\/Oz768nfuWeKDL3lN4cPP684ve3V\/FP\/Gsy+MdCtmAAY4ZjiG0HPgJ44\/1bENM2AGzIAYaLzo0MCLlpzwONktut8u9rd19FCAT524KU4dvzGOv\/bquO6K\/UGRka5n8MO\/GR992TsLfPD824J3dShOvnRLM2AGzMBqGPCo68bA2hQdLjjG75q33nBglMCLvo588kJRkNz6issL\/71ffCo+n9xSSfOLBH+YATNgBsyAGZiTgcaLDooDrkqUzRs\/8bLYsnyMx7gC9rLGWmW\/XO24fni1gznc9e\/eFB\/6zBnU+MjwSkihDD8e+Ppzw88I8sgvDH+YgV0GODY4TnbNPQI\/8T1OG0tjwB2bga4y0HjRAVGcnDhJ5cBPHBBLbXzLAuMI48ZgTqdPn45V44knnphpDj\/+PX9ltLwPfeZ0fOfJ\/z\/+m3seGvmkfLB\/+Uz91+Vl1vnX7X\/ZeV2dv7bvPJLjhOMgB371Syy15bc0A2bADKyk6IB2Tko58AvEpLdFMid+anjVOHjwYMwyh5tfeXAPlU\/+6fl48I8vfWD0mquvnqn\/unOadf51+192Xlfnv2fjz2FwHORIuyOW2s3pHskMmIG2M7CyoqPtxKzz\/G4\/+Efx3j\/92CW4+YUvF8vWrZfC8IcZMANmwAyYgQUxsLKig0uwORa0JnczgYHnvzqI9\/7JsOjIcPO3vlS0fP7hQXz+0Z3nOwqHPzrNwKInnx+32Isew\/2ZATOwngyspOjgJMUl2Bz4l0Ez49B3CnzLGKvNffKV2GtP3h\/jwPwpSH7tY\/ehGmZgDwMcQxw7OfDvSbRhBsyAGShhoPGig5MTJ6ySuRSvoCVeFqvrG9c3MaFuf+uWR+FRhX1XHRot93\/8l\/9dfPSXfjFeGF4VqcIouZOKJz0tAxybHD9l7fATL4vZZwbMgBkQA40XHRrYsn0M8P4OroJoZt\/3hQ+MXpGevi5dOsWIci3NgBkwA2bADExiwEXHJIY2LM5VkCtP3LNn1f\/PXz4avCpdyN9suifZhhkwA2bADJiBCgYaLzrGXYbl8izxirna3RADL77y4m0Whrz5W1+Oh2+6PfTK9Af3fzfuePzcpV+3LQL+WEsGODY5RssWh594Wcw+M2AGzIAYaLzoYGBOTpykcuAn3j5szowef\/aFOHHfvywWfHbf1YW85vxTcfczPxPP\/vJt8emfvKnw8eGv1sLCZoFjND9usfFvFhNerRkwA7MwsJKig4lyksqB31gtA\/y6LIUHs+CXaXUrha\/ZnvvknfHGGy6PraOHCQd5\/GZLYfhjYxjIj1vsjVm8F2oGzMBcDMxVdMw1shu3kgFej66JvfGGAzH44d8MFR7nPnEyHvvazlUQ5dz7hbNB4XHi3kfi2KmHAukrIGLH0gyYATNgBlIGGik6uPw6DdIJWl8tA6eO3xg8QKpZ\/I27z0b6a7T8SByFBoUHOpLC5TW\/8PvDvOfUzLKjDExz3JLb0WV62magywx0au6NFB1cfp0GnWJwzSZ73RX7RyviK7HcUvmHf\/2povCg+OD16c9\/9XOjHCnXD9vd+orLZRa3Xn7krodceIwY6aYyzXFLbjdX6VmbATPQFAONFB1NLcbjzM\/ArcNbKurl+a8OglsqL\/29D+15bfrNu69LVx4Fx5c++Ib41ImbLnnY9MR9jyjN0gyYATPQHAMeqZUMNFJ0zHrZddZ2rWS6I5M6\/tqr45lrXh\/vu+pXCvz6G+4ZvTb9\/O2\/HdiKnX3RXy1WxQOl3E7RsxxvvOHy4LYMQWLcckE3usfArMfgrO26x5BnbAbMwDQMNFJ0cNmVk5AwboLKQdJuXK5jy2Hg1NtvjAdf8t0FPvzEX4tb\/slL4m2Dl8ctv\/WSwFaM16ZzlYNZUFzoWQ5sihfFHnj0HC6jgwxwDHIsCuOWoBwk7cblOrYyBjywGVgpA40UHayQk5DASakKykHSzmieAa5UpO\/joKDgIdF8Jtcf2B\/cVuErtCowyNUVD+K04Wu4SKObDHAsClXHLX7lILu5Us\/aDJiBZTPQWNGRLoSTUhXSPOurY4DCg5eBUVAAHhLl6gW3TZDMTIXI1tFDRfFBDn6ueFB86I2l6cOpxI3uMlB13OLv7qoiwpM3A2agEQZWUnQ0sjIPshAGKCgAD4mq4EgfNv38oxe\/Fru1+9IwBj5210PFN1jQ03xswwyYATNgBjaTARcdU27306dPB0ib5Tax3IcNiAnYQDYSG6AL2EA2EhugC9hANhIboAvYQDYSG6AL2EA2EvuWb38+dDuFr8X+449tF5xwdURXO7jSQT55ujJCW4BfwAaykdgAXcAGspHYAF3ABrKR2ABdwAaykdgAXcAGspFPPPFEsV50gRwgG4kN0AVsIBuJDdAFbCAbiQ3QBWwgG4kN0IXcln+CdNgMmAEzsFAGXHRMSefhw4cDpM1ym1juwwbEBGwgG4kN0AVsIBuJDdAFbCAbiQ3QBWwgG4kN0AVsIBuJDXjY9J9\/43sDXPM7H4i3\/MZTxRtJdcuFXAoO8tAB7QC6gA1kI7EBuoANZCOxAbqADWQjsQG6gA1kI7EBuoANZCMPHjxYug\/kediANgI2kI3EBugCNpCNxAboAjaQjcQG6EJuy29pBsyAGWiSARcdTbK9RmO9\/uXPxYG3nSxWxA\/C\/fijd8bzD38ubv7Wl0e48uwfFPG1+\/CCzIAZMANmYCYGGi86eMp9ppm6UasYOP\/0meLFYaXntbMAABAASURBVJrUf\/nnn4m7n\/7pS\/B7n\/q\/lWLZcQZ87HZ8A3r6ZqAFDDRedLRgzZ7CAhm47NV99Rb7rjxUXP3gCoj83G5JHzYdJVsxA2bADJiBjWOg8aKDr9b5X0zrs5\/tHxYdKjDOP3MmLnvVm+LAW+8I\/FqlX4UuJrotfex2e\/t59magDQw0XnSo4EBWoQ3ELGwOG9DRlSfuGa2SH4gbGbsK32Txq9B3yeiw4Hhl+sgqEDfMgBkwA1UMNF508K+lSaiarP3tZEC3VZgdPxL3zcE26h6cuNc\/\/LaHkA4ak45b4h1clqdsBsxAgww0XnTsrs1izRjglgrFB8t65tS7gwdN0fWODvRjpx4Kio\/3\/tZThdTr0okZZsAMmAEzsP4MrKzoKLs8u\/50r\/cKr0pus\/BjcKz2Ha+9OvTCMB4q5TbLg3\/8QiB5XTq\/TusHTWGqO\/Cx251t5ZmagfEMNB9dSdHBSYtLsTnwN0+BR5yHgRe+Ogie4wC8p4OrHXx7BT\/9UmgAdMALw27+jv2oBXjeg7eauvAo6Gj9B8doftxi42\/95D1BM2AGVs5A40UHJydOUmUrx0+8LGZfOxngGY5znzgZAt9gQcfPjPNbKBQZ73v95cGPyaW\/ZKtvuBDnKgi3YXQ7Ju+Dfo3mGeDY5BgtGxk\/8bKYfWagawx4vstjoPGiY3lLcc9NMsBXYq89eX+Mw2N\/55\/E2Rf91WJa6Y\/B3f0HOz8Sx2+18CNyJFBsFIXGXTvPfVB4cIUE6dswMGSYATNgBrrPgIuO7m\/Dla2AwmMc\/vdv\/LV4ct\/VxY\/DbR09FFu7v0LLMx26esGDptxyYREUGBQf6Pj0LAg2ft+GgQnDDKyKAY9rBuZnoPGiY9xlWC7PEp9\/We6hTQxcf2DnGY6tYeGheXH14oqfuT94kFQ+JMXG1rA4+dIH3xCfOnFT5W0Yco1mGeDY5BgtGxU\/8bKYfWbADJgBMdB40cHAnJw4SeXAT9xYDwauu2Kn2OA2iVaUPseBjysYAB2oQEEX8tswXBFRzLJZBjhG8+MWG3+zM2nPaJ6JGTAD9RlYSdHB9DhJ5cBvrA8Dt95wIK49\/1Tc\/K0vx7964HeCb7Tc\/K0vxYM\/\/G\/in\/3ot+L2g39UxG4exrVqCpSyqyDpbZgHHj2ndMsVMJAft9grmIaHNANmoIMMNF508K+iDvLkKc\/AAIXC61\/+J8Uvz+778A\/GkydvK3DhHx0P7L\/z++8uYvw6LYUHt1bSYbgCwsOl8ukqyDeefUEuywYZmO7YbXBiHsoMmIHOMNB40dEZZjzRhTCwlTzHoQ4\/+vJ3hvDgS14jd1Bk8FVanufQQ6TcSsFf4NxOsaHbNqOGVsyAGTADZqATDDRedHAp1v9i6sS+sZBJ6upE2tnZF10dH33ZsPAY4sH9352GgpeEccVj6+jhkZ\/bLZ\/\/+nNFUYKT2zbILqLLc\/ax2+Wt57mbgXYw0HjRoYIDWYV2UFM+i9OnTwdIo7lNLPdhA2ICNpCNxAboAjaQjcQG6AI2kI3EBugCNpCNxAboAjaQjcQG6AI2kI3EBuiAt5TGgYOoccezH4q\/9z294B0d73vd5YVPH3wt9gP3PRTXvuhccHsGP1c7dJuFgkR++gfkCNhANhIboAvYQDYSG6AL2EA28oknnijdB\/I8bEAbARvIRmIDdAEbyEZiA3QBG8hGYgN0Ibfln0ZyvJKPrAJxwwyYATNQxUDjRQf\/WpqEqsm2wX\/48OEA6Vxym1juwwbEBGwgG4kN0AVsIBuJDdAFbCAbiQ3QBWwgG4kN0AVsIBuJDdAFbCAbiQ3QhWtv\/3Wp8eOP3lkUFZcfOBAREVvJbZi7v\/BcvOU3nor82Q0KjlNvv3HUB\/2DkWOoYIOhOvrDBiPHUMEGQ3X0hw1GjqGCDYbq6O\/gwYOl+0Cehw1GDYcKNhiqoz9sMHIMFWwwVEd\/2GDkGCrYYKiO\/rDByDFUcnvomvpv0nFLfOpO3cAMmIGNYqDxooN\/IW0Uw17siAFeJPbS\/rsKm9ek822Wwhh+8AxH+nVanuHgmyzD0Ojv+GuvCb4+O3JYaZSBth67zAs0SoYHMwNmYCYGGi86ZprlhjZax2VfeeKe0G0Wvs2SrpGCggdJt44eHl75OBwUIsdfu\/NGU\/Lu\/eJZhGEGRgxQbPgKy4gOK2ag9Qw0XnRwguBE0XpmPMGFMsBVDX6JFsQVO892MAA\/DodMsTW81QJ4IynPfWwNixDiXP3Q69OxjWYZWPSxW3UewJ+iapXkMKequP1mwAy0j4HGiw5OFNCArALxajjSRQa4nUKBAeLr\/2yqJXC1g6seNOKbLBQf6EazDHC8MiKyCsTrgPZlefgpJFLgy3PxkZP7bZsBM9BuBhovOjhRTEK7KfPspmGA5zjyX6Lt\/cS9xa\/Tqh\/i+646JLNU6moHQQoPpNEsA5OOW+J1ZjRrwUA7oDHQBXzoSMMMmIEGGJhxiMaLjhnn6WYdZoDCI0UceX1gH\/nkhQDo+64cX3TwvIeudvAVWt7n0WFKNnrqdYuTnCTaAfzIFPIhDTNgBtrLQCNFxzT\/Apkmt720embLYOAjxy9+XZarHby749iphwLpZz2WwXjENMfjNLnLma17NQMrZ8ATmMBAI0VH2Rx8gipjxb5xDPCeDp7vIIev03LFQ5Ii5DW\/8PvFG02JG8tjoI3HLlc9lrdi92wGzMCiGFhZ0bGoBbifzWGAWyoUGumKdcsFHw+Y8kZT8rANMyAGeCNrG6C32bZhLvkcljq33Tc552PWtTd1bm0s8HVMzSpddMzKnNs1ygAFxYn7HrlkzOOvuyZ4t0f6YjHl0YYihdsvvg1zCXUb5eCNrG3Awd232bZhLvkcPLedt03nvEyyl8nbOl7Bc9GxUafe9i72\/DNngnd5VOLhQVx59g+KBfDuDm61YFBQIHnQFD86xQb+Y3ftPO9B4eHbMDBjtIwBT8cMbBwDLjo2bpO3c8Hnnz4TvKG0Cvs+\/INx99M\/HW\/5y18rfrMl\/QotBQaFBs97qBih0MDHavH5NgxMtB\/8y45LyinwtX\/mnqEZMAN1GHDRUYcl5zTGwGWv7kfxi7TDEZHCM9fcMvREXH9gfyEpMFRIUGDwECkogrsfFBsUJ1\/64BuCt5tW3YbZTbdomIGqYuKxxx4LYkLD0\/JwZsAMLJEBFx1LJNddT8\/Avx9e8SjeWrrb9MBb7wiw\/9VvKjzcJimU4QcFxVCM\/riyAUaOXSX15bdhKFh20yzMgBkwA2ZgyQw0VnSkl0vRWRcyB35jcxl46W3vCq52wADFB894oF9\/xWWIAvp2CgUEVy+4kkEBcv0VO1dBiqThB8WGvkrLVRC14yqJch949NwwsxN\/K5tk2TGa+7BXNkEPbAbMQGcYaKTo0GXSurIz7HmiS2GAKxvquPiBOBm7kq\/Flr0MjCJjNyVUVMgmRgEiW7dpvvHsC3JZljBQ95hVXkkXdpkBM2AGRgw0UnSMRrNiBmowwGvReZaDVH4o7puDbdQ9oIDg6sWxUw8FEjtNoMjQVRCubBDj1gy3U4g9fm6n2LguuzpCnmEGzIAZMAPLYcBFx3J4da9zMsDVDv0eyzOn3h18u4Uut45e\/I0WigcKCfyAqxsqMLC5nYKPr9Ii8fFNl89\/\/bmgLfatNxxAGGbADJgBM9AAAy46piRZb9BLm+FLbfTchw2ICdhANhIboAvYQDYSG6AL2CAi5ApsMHIMFWwwVEd\/2GDkGCrYYKiO\/rDByDFUsMFQHf1hg5FjqGCDoTr6wwZy8AzH6Y++P8CLr7pYYOhqB99Y4QrG1tHD8b7XXR43f8f+4iu0FBY82\/Gzt+yPa1+2r+hOt2Ho\/4P9ywsfHxQeSPLSIoU8QEzABrKRejsiukAOkI3EBugCNpCNxAboAjaQjcQG6AI2kI3EBuhCbstvaQbMgBlokgEXHVOyrbfTpc3wpTZ67sMGxARsIBuJDdAFbCAbiQ3QBWwgG4kN0AVsIBuJDdAFbCAbiQ3QBWwgG4kN0AVsIBuJDdABt1Mu\/O6HA6DjK8PW8IrH\/\/r2m+J3\/94bgoJDxQN93f1j3zVqwm2Xt\/zGU\/HxL+\/cTlGAKx9pHn7aAnQBG8hG6g2E6AI5QDYSG6AL2EA2EhugC9hANhIboAvYQDYSG6ALuS2\/pRkwA2agSQY2q+hoklmPNRUDPMdx7cn7owxpR\/uSqx+pP9X5Vkv6WnRupaS3YZRLnnRLM2AGzIAZWD4DKys6+IpdjuUv1yO0mQEKjzJceeKeYtpHPnkh9JxH4RjzQUGh2zBbw1sx3JbhagigGYUIz3ygG9MxkB+32NP14GwzYAY2lQGKjsbXzklKX7FLJf7GJ+MBW8\/AS\/vvCgqOWSa6NbwNA3gjKbdhALdW6Es\/DIdu1GOAYzQ9ZqXjr9eDs8yAGdhkBhovOjg5caIqIx0\/8bKYfWZgUQxsDa980BdXO8re90HMuJQBjk2O0UsjUby2nHhZzD4zYAbqMLAZOY0XHZtBq1fZZga4xcLtFubIg6YUH+iGGTADZsAMLJcBFx3L5de9L5CB88+cCb5SOwl1htTVDnJ\/6t5Hgq\/RHjv1UCF99QNWDDPQDgY8i\/VioPGig8uzVZdhq\/zrRblXMysDvCDsyZO3xSRQlEwagwdNueJBHt9s4U2lklz94C2nftAUdi7Cx+5FLqyZATMwGwONFx0qLJA5tITUL5+lGRAD\/CAcr0nPgV85kyQFBYVGmqdbLvi45cLLxcjDNiI4LuEBmQM\/SP3YxrIYcL9moJsMNF508K+ladBNWj3rZTLA12p5Tbpw2aveFOj464xLQVH2zZXjr7sm+Jpt+o6Psrw6Y6xjzjTHLbnryIHXZAbMwHwMNF50zDddtzYDexl47K29KPsl2r1Zey1+WZbCA++er9De+wiu4NYLfgzyuCIiybMf7\/2tp\/zsB+S0EJ6SGTAD7WZgZUVHfhkWu91UeXZtY4AfgmNOvC5dv82CPQk8s0EO7+vguY5Tb78RswAPk6LgJ45+7xfOxrG7dh4ypQB58I9fCCT9bOKzHxyrAvygIw0zYAbMwCQGVlJ0cJLi8ivQBNHxy7Y0A5MY4E2lekMpBQgPmk5qk8avP7C\/MLmyoec5eJiUQiL9Bgs+rnSQTCHCj8yhA\/ztf\/aDmS4GHKMcq0A9ouOXbWkGzIAZqGKg8aKDkxMnqbIJ4SdeFrPPDJQxcNXuK9KJ1b3acd0VO8UGxQTtwEeOX7zaQSHBVQwkMYGv2fJLth\/90as38tkPjk2OUfGRSvzEU591M2AGzEDOQONFRz4B22ZgWgb4SizPcYDnH\/7ctM3j1hsOFG340LdTuIJBQUFhwa0VYjnu\/eLZ4ArIpx\/5syLEFZL82Y8i4A8zYAbMgBkoZcBFRyktdraZAZ7hOPeJkyFMO1eKCooM2nFrhEICHd9O7DLMS8CVD66AnPy9fxtlz3488Oi5S9rYYQbMgBkwAxcZaLzoGHcrEsvWAAAQAElEQVQZlsuzxC9Oz1rzDLR3RL4Se+3J+6MMvLNDM\/\/m4GNSK2X68CiFBM9xUEggsdOGPO\/B12i5CiI\/t2ZGV0l2nw3hWzGKr6Pk2OQYLVsbfuJlMfvMgBkwA2Kg8aKDgTk5cZIC2EiAH9swA1UMUHiUgfd06OVg3xxsF69Lr+oDP7dGKCTQAVcxKCTQAVc9ADp+8reOHiqe5cAHeIcH7R4\/9wJm6FmRwljTD45RjlXAEpEAP7ZhBsyAGRjHwEqKDibESSoH\/rbC82o\/A3ybRbPkeQ\/pVZJCgpeBbR09HIArGtxe4TkNPd+htrqqgX3y+74dERQc\/G4LEkf6rAj2uiI\/brHXda1elxkwA4tloPGig38VjVvCpPi4tk3ETp8+HSAdK7eJ5T5sQEzABrKR2ABdwAaykdgAXcAGspHYAF3ABrKR2ABdwAaykdgAXcAGspHYAF3ABrKR2ABdwAaykdgAXcAGsvn6bO\/7by\/Ma4a3YQpl+EEOGKqjP2yAY2t4BQN8+Icuj5+9ZX9QeOBHXvuyfaiRPvtx00ufC31tlqsgJJB3y7c\/jzoC\/YORY6hgg6E6+sMGI8dQwQZDdfSHDUaOoYINhuroDxuMHEMlt4euqf8mHZuT4lMP6AZmwAysHQNzFh1rx8fEBR0+fDhAmpjbxHIfNiAmYAPZSGyALmAD2UhsgC5gA9lIbIAuYAPZSGyALmAD2UhsgC5gA9lIbIAuYAPZSGyALmAD2UhsgC5gA9nIw+\/91TjyyQuoI5ADRo6hgg2G6ugPG4wcQ+XuH\/uu4efOH8968MzH\/\/yFfcELwna8O5\/k5W2xwU7Gzic22LF2PrHBjrXziQ12rJ1PbLBj7Xxigx1r5xMb7Fg7n7m94\/WnGTADZqBZBhorOvhXEGB5yCoQN8zAPAycf+ZM8UwHX60dhzpjcAsmf\/YjLzjq9NPlHB2rrEF6mSRumAEzsAIGOjRkY0UH930B3CDHgRzDDMzKAG8mffLkbTEJFCR1xqDwSJ\/94NYKt1549kMPm3L7pU5fXczRscrcpVdJcgwzYAbMQBUDjRUdmgAnK+mWZmCZDPBtFr5KmwP\/LOPy3AfgjaQUHBQeW0cPj7rix+BGxhoqPnbXcKOu95K8uhYy0GjRwSXZnAN8Qh6zbQbmYYCv1vJV2hz45+k3bUvhwbde8PEjcOm3XPCtCzhG87XgE\/KYbTNgBsxAGQONFR2cnPJ\/KcmHH2CXTdI+M9BmBtLfbeFhU4oPrnrwsjGk3nja5jWMmxvHJcdnmiMffoCdxq23mAFPzQyskIFGig5OSJyYJq2THHIn5TluBtrEAM916DYLX6Gl0KDwQEdSiPCtly5eBeF45LicxDc55E7Kc9wMmIHNZqCRomOzKfbq28LAY2\/tRZ2Xhs0yX91iUVsKkdTHC8R42LSLhYfWtObSyzMDZqABBlZWdPCvIv511MAaPYQZiLMnbytY4Efi6n5rpWhQ44OCgleip6lvfMXl8akTNxWvTU+\/cpvnpW26ovvY7cqW8jzNQPsYWFnR0T4qPKN1Y4DigisbgLeVan38Sq30RUh+6I3Cg764woHktoquavCVW77tgp88nvEgzm2Y1j\/3waQNM2AGzMCCGHDRsSAi3U37GKC44MoG4EfgljVDntmgbwqOT\/3kTagF0qsafMuFOAHyKTgoPNbhuQ\/WZJgBM2AG6jDQSNHBbRQuyWpC6PhkS1b5FV+WZNwUyxrH\/TbDAF+JLfv5e3yzvqMjm3mpef2B\/UFhoYdKuapxxc\/cHzxESoFBPG1Ibtuf++A45djQvNHxyZas8ituaQbMgBmAgUaKDgbiRMWJCaDjS1HlT3OWqTMnYZnjuO9mGKDwKAPv7NAMuO0ifR553RX7i+ZctUDZOnoo8mKCKxuKU2xsHT0c\/JJtF5774Ljg+ATorDFFlT\/NsW4GzIAZgIHGig4G44QF0HNU+fO8MpuTXpWfmFCVg39cDnGjBgMdSKEQeWn\/XcVMuf3Ccx+FMcfHrTccGLXWcxwUExQVFBej4K7CFZB7v3g2eLZj1xX5cx9cGVGsDZLjE5TNpcpflmufGTADm81Ao0XHMqimWCjrFz8nwxT4ynLr5JS1s6+bDFx54p7Qg6X8Psu8q0if1+BrsSomuKJBrKrw4NkObr\/wMClzIJc26A88eg5hmAEzYAbWioFOFx0UERQM024R2gHazdKedlPAqS1k4Kph4aFpPXPq3VJnlqfefuOoLcUEz3FQTCCxFeS2C0WIigv83HbRFRI998E3YogZZsAMmIF1YqDTRcesBQPtABtSxQe6sTkM7Lvq0Ohqx0v77wxus5ShLiPcHknfx8EtFIqJvD2+raOHiuc5uP2i4oMrJLR5\/NwLRRM9J1IY\/jADZsAMrAkDqys6WkIgxQeFh4Ddkql5Gktk4PzTZ+L8M2eKEbjFUgUKkSKpxgeFx7O\/fFtsHT1cgKsa3DLhHR1AXYyualyxP9IrJMfueigoPMhLnxPBNsyAGTAD68BA40UH\/3MfR9yk+Li2s8YoNIRxfTC306dPx6rxxBNPrHwO83DQhvmffeqpnU39ilui9\/23X4IY+kkgL1\/rpPm\/7ZUXAnz4hy6Pn71lf9zy7c8XuPZl++gyuKrxgfseKrbhtS86Fzd\/x863X1RwkEebfNx57WLwOT7Y\/8c1nxQf19YxM2AGVsNA06M2XnTwP\/eqkxN+4k2TUHc85nb48OFYNQ4ePLjyOczDwaLnz34zCfl8r7n66mKzH7j5B+Lwe381jrzvw4VEB\/hJIC9vO+v87\/6x76LLAnd\/4bl4y288Fbf\/v8\/Fg3+8c0ulCAw\/yMvHXIQ97HquP\/b\/I0eOlPaBn3hp0E4zYAbMwC4DjRcdjMvJiZMUwEYC\/NiGGZiGgQsXLkQK2qY2Or5Vg9svdZ\/7WPVcq8bnGOVYBeQgAX5swwysBwNexbIYWEnRwWI4SQGdsNDxG2ZgnRmg8Kh67oNnQFg733bRcx\/YbQPHKvCx27Yt4\/mYgfYzsLKigxMW0MkLfZF0pf3SN8C3yDHcV7cY6PV60evtoM7MX\/GPIy77ztuKNnl+r9crXL1er4j3er3C1kev1xv5e72e3IXs9XqxdfRQ\/P0fOByf\/qnvibve8ap4x+uuGfoOF3E+KDyQvV5v1A92GXq9yTll7Wb1cSwBjickmLUvt+sWA56tGZiXgZUUHZykOGEBFoAE+LGnBW3L2uBPUZZj32Yw0Ov19tyCoZgYt\/Ir3nYyvv5fRTz\/h\/cX7Xq93iXpvd7ePpXQ6+31c3un19vbvte7NOfW\/+TAqPDgq7W93t6cXm9vH4zX603OIW9R4BjVMUWf0vFjG2bADJiBcQw0XnRwcuJEVTYp\/MTLYvaZgVkZ6PV2\/sectqeY4EoGX4nVb7AgQa\/XKwqONL+scMCX5qD3epeOhT9HWVtyuALCbZZzv\/K9ceCn\/7\/iVen8bgsvGvvJ33y4uOpBHuj1Lh2Lfnu9S4sT8ucFxybHaFk\/+ImXxdbf5xWaATNQl4HGiw5OTuMmNyk+rq1jZmBaBvj9lXOfOFk0Q4LCmPGD\/+mnTXu93p5CIY1V6VtH995m4XdYuPKBpBDhLaereOZj0rE5KV61XvvNgBnYHAYaLzqgln8RjQM5hhlYJgP88Bv9X3vy\/gC5zlUQwG2YXm+6wqHX28nv9XauRFy4cIHuZwZvLeXqhzrgfR686wO717s4Vq+3o+NfFsYdt8TSca2bATNgBnIGGi86ODHxLyLAZJCCbKRhBppggOIDMBYSoD95R7+4xZI+11GneOj1LhYadfIZKwUFxYn7HkldxVtK+dVavvWSfuWWJMYoA7FFw8fuohl1f2Zg8xhovOgYRzHFBye2cTmOmYEmGLjm5P2jYZ7e\/UG4Xq838s2ujG\/JD71ReJDFK9SRgOc6kDxsmr5SnVsu5CPJ4dmPXq9XPAtCflPwsdsU0x7HDHSbgZUWHT5RdXvn6crsLwxvb\/R6ewuGXm\/nikTZGpR\/5e4v0fIbLb1edX5ZH6mv19s7dhrLdX1V9rt\/\/p8WX6XVbRWKil5vZw4UI9xy4fkOvmp77K6HgoKDHL6Ci59+lvnsh4\/dfMvZNgNmoA4DKy066kzQOZvBwLJXqUKi1+sVD3ZijxuT+Mtue3fwXAfgNgvfdBnXhhjter2dMXq9HYmP2DS4\/sD+4qu6FBF8kwVQTFzxM\/cXVzGI0x++L\/9P\/3kQBz\/ykX+BuwBXQHj2YxUPnRYT8IcZMANmIGOg8aLD\/0LKtoDNhTNQ9T95\/EI+KP4yH1+tpeAgxtdpi8LjsT8o3t+BLhAX6CsFfmwkSHVsAf91V+z8+BvfVsGP74F\/fS648oENuIqhODaxX\/yd00WRUvbsR\/6MCG1mgY\/dWVhzGzNgBlIGGi86GDw9eUnnWQ6ATY4BA0abGODrtU+evC0u\/KPjgUxB8bGIud56w4FRN7pCwavTv\/TBNwRIv047StxVuLKxqwZt9OwHfm69KDaP5PjkOKUP6dgAG79hBsyAGahiYCVFB5NJT1DoAjHDDLSRgQNvOxmg9\/23FxL9slf3FzpVPa9Bp9wa+dBnzqCOBUUFVz94hoMHSZWc9vXAo+fknltyrKoTdEG+NsrTp0\/vmRY2SJ3YYJm+J554IpY9Bv2DZa6D\/oHHWP5+lXK8DvrKio55yHNbM9A0AxQYB956R4Cg6NjV9RXbRc7n1NtvHHWXFhMUFdij4FDhQVOKi6Fa\/HHbhYdKC2P4oWc\/+FbM0NzYv8OHL75wDRKwAbqADWQjsQG6gA1kI7EBuoANZCMPHjwYuQ8bEBewgWwkNkAXsIFsJDZAF7CBbCQ2QBewgWwkNkAXsIFsJDZAF7CBbCQ2QBewgWwkNkAXsIFsJDZAF7CBbCQ2QBewgWwkNkAXsIFsJDZAF7CBbCQ2QBewgWwkNkAXclv+LstGig4uvU6DLhPquZuBeRng1kj6Pg6uZFBMqF++uQKw8XMbhVsvFCD4uJXCrRnaPX7uBVyhZ0UKY4qPaY5bcqfo2qlmwAx0m4GZZt9I0cHlV80OfRKUa2kGNpUBCg9eBsYzHICCgisaKjDwiRsKDIqQjxy\/eIWEh0c\/\/\/XniheLkZc+K4JdFxyrykWfBOVamgEzYAbKGGik6GBgnaz41xDA1yX8xV\/8RXzlK1\/ZM2VskDqxwTJ9X\/va11ozF9YKlrle+gerGOPhbzydDlvwDv+p82t\/EvGVP\/zD1FXkLWLOW0cPBfgHf3Nf\/MR3ng8KDwZCfsd\/OBt\/8W9Ph579oPB453\/67wofVzl0m+Uv\/ckfxXfuf4ZmM6Hrx+5Mi3YjMzArA243loHGig7NoqsnsD\/\/8z+Pn\/u5nyseAtMDVNhANmvEBrnv\/e9\/f9GWHEDOrL5f+qVfilnbzjPuJrb9H+78RTbXCHDw8z\/\/83u25T8c1ht\/\/1d\/bY+PvGVvo5d95ePx\/Of\/j2JuPOvBMx\/3nvpfRj4CFCKvOHNfeDYCbAAACKRJREFUsb9gz4OuHrvzrNltzYAZWCwDjRcdmn5+Amv71Y8Xv\/jF8Y53vKN4COzw7kNp2EA2a8MGue8973lP0ZYcQM6svmPHjsWsbecZdxPb\/t0f\/WE2V\/CVWN7T8YP7\/lW89cDZuPyffzyw8f\/I9RHkLXObl3H\/U+95Z\/zKB36imB8fXN34s+v+Zvyl\/+zNmAXwkcf+UjgW8NG1Y3cBS3YX8zPgHsxAwcDKio5i9OGHTmBICg8wdLfu77LLLovjx4\/vmRc2SJ3YYJk+io5lj0H\/YJnroH\/Q5jH+9g\/t\/A+cd3Sc+8TJ+IFh0XHsstOBDvAfuy5CeVoL6wKykdgAXcAGspHYAF3ABrKR2Cfe83cjffbje3\/oR+OdP\/aO0W0Y8h6\/4g2X7Lv45wXHrMBxC+bt0+3NgBlYbwZWXnRwohJ0Altvyr26LjHAV2KvPXl\/pOj9xL0jW2v5989Mfp+Gcpchee4D8EZSHjYFPHzKWNx64WFT9EVCxy3Sx+6MzLqZGdgwBlZWdHCiAjpZITeM+5mX++Y37\/zre+YOVtywa\/On8Ejx5v\/25wJ731WHRkz+2eBjI70tSv5tlkXNi+MWcMwKi+p73ftp877vuc2297WZt9lWtNxWjRcdnKxAF09WzLsNYJdowzxmncO6zP+Vr\/\/e+PjZy1lOvPHjfxSz8rGsdv2\/8ar4Kw\/8b8X8\/vTX\/utCzvOheTZw7M4zzdK2mvuqJZNb9Ryqxvfcjsx0DC+bN\/pfJzRWdGhH7+IJiw2ueVs+FubgIgcnHzgXRz55obWcPP6F3y6e+dA2Y1+eFj52L25v8WhpTprcB6Y9Ztuc30jRwUlLJKBPgnItzYAZSBhYgcqxqmHRJ0G5lmbADJiBMgYaKTqmrQjLJmqfGTADzTPgY7d5zj2iGVhnBhopOtaZQK9t5Qx4AmbADJgBM9ARBlx0dGRDeZpmwAyYATNgBrrOgIuOrm\/BqvnbbwbMgBkwA2agZQy46GjZBhk3nfwhvnG5bYzl88du4zzL5lQ1V\/wpytrat5kMpPsFes4CvhR5vCmbOeRj4UuRx5dpp+NKT8eTTzKNNaFrXGQ+Hr4Uedx2xKYVHZ3d5uzI+UN9+Lq2oHwNXZh\/Fc\/48\/Xg68KaPMflMsB+MG7fmBRf7uwu9s48Llo7Gr5xc9\/JWu5nPr5GW\/Xc8vGx2zI3zaPt0kVH27fQmsyPg5MTSdeW09V5d41nz7d5Btq4b7dxTtoyZXPr4jlN61mV3Ck6VjW6x90oBjhoU3Rh8T6pdGErtW+Obd9vOA7bOkfmlqJ9W9czmocBFx3zsOe2UzHASS4FJ5apOnCyGegYA+zjAvt+x6a\/kunCUwr4W8lEKgZlPkJFyszuTWjoomMTtnIL1shJpAXT8BTMQKMMsN8L\/I+q0cErBmMezKkivFJ3W+clUsQd8wTYilnWY8BFRz2enGUGzIAZ6DwD\/E+S\/1l2ayHtma25m39buOiYn0P3UIMBTnY10pxiBtaCgTbv78wtBYRjI1eNtsxj1Tys8\/guOtZ567Z4bZxc\/K+GFm8gT631DMwyQY65HPSDD9k2+DzRti0y\/3xcdMzPYSM9cFLgAEyBr5HBFzAIc03nvoAuV95FvibWh2\/lE\/MEVs4A+wH7Qwp8mhh6GkPHp\/gqJfNgPinwNTEnxknHzcfM4+Tiy\/OWYTMO46XAp7HQ0xg6PsUtdxhw0bHDQyc+2YFTdGLSySTTuaMnodarVfPFn6L1C1n7CbZngel+gZ7PDF+KPN6UzRzysfClyOPLtNNx0fOx8KXI48u003HR87Hwpcjjtv1GUu8DZsAMmAEzYAbMQEMM+EpHQ0R7GDOwSgY8thkwA2agDQy46GjDVvAczIAZMANmwAxsAAMuOjZgI3uJVQzYbwbMgBkwA00y4KKjSbY9lhkwA2bADJiBDWbARccGb\/yqpdtvBsyAGTADZmAZDLjoWAara9Yn3zdvw5LaMo82cOE5mIFJDLTleGnLPCbx5XgzDLjoqM2zE2GgyRNIPhbff2cOhhkwA9MxkB9L07WeLjsfy8ftdPyte7aLjnXfwl6fGTADZsAMmIGWMDB30dGSdXgaDTCgf8EgQToktpD60fFLSscG2CnwAXySqY4vB3GhLIZPcSS2YQY2hQHt80iQrhtbSP3o+CWlYwPsFPgAPslUx5eDuFAWw6c4EtvoPgMuOrq\/DRtbgS6TIoEG5oSALWArJolP8TKfYuQRx5aUjp2DfOIC9iw5eRvbZmBdGODYYC1IgA44VrAFbPwp8Ckuf+pTDB9xbEnp2DnIJy5gz5KTt9lguzNLd9HRmU3VzolysuDEkc4OG3\/uS23i5KW+afWyPugTf9oXvtS2bgY2nQGOkfy4wMafcoMvtYnnvjReRy\/rgz7xp+3xpbb19WDARcd6bMfOrSI\/oXDCAZ1biCdsBjaIgc4dtxu0bbqyVBcdXdlSLZ4nxUKOOtNN23AyA3XaOccMmIH5GUiPP+l1elUukmMW1GnnHDMAAy46YMGYiwFOOmUY12l6wqLtuFzHzIAZWCgDRWccd2UoghUfPm4riLG7NgMuOmpT5cRpGODkNE2+c82AGVg9Az5uV78N1n0GLjrWfQsveX38Syk\/UWHjn3Zo2k3ThjHyNtj4p+nHuWagYGCDPjhGOFbSJWPjT311dNrVyVMOY+RtsPErx3J9GXDRsb7bdmkr4wQBNAAnC2wBW7EqSY7yJfHl+Yrlftm0UQ4SWzFLM2AGLjLA8QHk4VjBFrAVq5LkKF8SX56vWO6XTRvlILEVs1xvBlx0rPf2Xcjq0hMCupB2Lh8y9aOX+eQnJsiHBPIjZSNzEBfKYnV8eY7tEQNWOsoAx4Smji7Ih5QPiZ2izEccfwr5kGBcjLiQ58mPJIZMUeZL49a7wYCLjm5sJ8\/SDJgBM2AGzEDnGXDR0flN6AWshAEPagbMgBkwA1Mz8B8BAAD\/\/z\/wI4QAAAAGSURBVAMAFe+ylFKKwDkAAAAASUVORK5CYII=","height":191,"width":433}}
%---
%[output:56061519]
%   data: {"dataType":"text","outputData":{"text":"\nPlot saved automatically to: \/tmp\/Editor_rplpi\/results\/combined_convergence_analysis.png\n","truncated":false}}
%---
