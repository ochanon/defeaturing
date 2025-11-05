clear
close all
clc

%% Set problem data
epsilon_values = 1e-2 ./ 2.^(0:6);

filename = 'results/test09_pos';
saveIt = true;
plotIt = true;

problem_data.c_diff = @(x, y) ones(size(x));
problem_data.g = @(x, y, ind) zeros(size(x));
problem_data.f = @(x, y) 10 * cos(3 * pi * x) .* sin(5 * pi * y); 
problem_data.h = @(x, y, ind) zeros(size(x));

[problem_data, problem_data_0, problem_data_Ftilde] = set_boundary_conditions(problem_data);
defeaturing_data = set_defeaturing_data(problem_data, problem_data_0, problem_data_Ftilde);

method_data.degree = [3 3];
method_data.regularity = [2 2];
method_data.nsub = [16 16];
method_data.nquad = [5 5];


%% Main
number_of_epsilons = numel(epsilon_values);
error_H1s = zeros(1, number_of_epsilons);
error_H1s_0 = zeros(1, number_of_epsilons);
error_H1s_F = zeros(1, number_of_epsilons);
error_H1s_boundary_representation = zeros(1, number_of_epsilons);
estimator_H1s = zeros(1, number_of_epsilons);
measure_of_gamma_r = zeros(1, number_of_epsilons);
measure_of_gamma_0 = zeros(1, number_of_epsilons);

error_Linf = zeros(1, number_of_epsilons);
error_Linf_0 = zeros(1, number_of_epsilons);
error_Linf_F = zeros(1, number_of_epsilons);
estimator_Linf = zeros(1, number_of_epsilons);
error_W1inf = zeros(1, number_of_epsilons);
error_W1inf_0 = zeros(1, number_of_epsilons);
error_W1inf_F = zeros(1, number_of_epsilons);
estimator_W1inf = zeros(1, number_of_epsilons);

for iter = 1:number_of_epsilons
    epsilon = epsilon_values(iter);
    fprintf('----- epsilon = %f -----\n', epsilon);
    
    % 1) BUILD GEOMETRY
    [srf_0, srf, srf_F, srf_Ftilde] = build_geometry(epsilon);
    problem_data.geo_name = srf;
    problem_data_0.geo_name = srf_0;
    problem_data_Ftilde.geo_name = srf_Ftilde;
    
    % 2) SOLVE THE EXACT PROBLEM
    [omega, msh, space, u] = mp_solve_laplace_generalized(problem_data, method_data);
    
    % 3a) SOLVE THE DEFEATURED PROBLEM
    [omega_0, msh_0, space_0, u_0] = mp_solve_laplace_generalized(problem_data_0, method_data);
    problem_data_Ftilde.h = extract_boundary_dofs(msh_0, space_0, u_0, defeaturing_data.gamma_0p_sides_in_omega0);

    % 3b) SOLVE THE EXTENSION PROBLEM
    [Ftilde, msh_Ftilde, space_Ftilde, u_0tilde] = mp_solve_laplace_generalized(problem_data_Ftilde, method_data);
    
    % 4a) COMPUTE THE H1s DEFEATURING ESTIMATOR
    [estimator_H1s(iter), measure_of_gamma_0(iter), measure_of_gamma_r(iter)] = ...
        estimate_defeaturing_error_H1s(defeaturing_data, msh_0, space_0, u_0, msh_Ftilde, space_Ftilde, u_0tilde);
    
    % 4b) COMPUTE THE H1s DEFEATURING ERROR
    [error_H1s(iter), error_H1s_0(iter), error_H1s_F(iter)] = defeaturing_error_H1s(msh_0, space_0, u_0, [], ...
                                                  msh, space, u, defeaturing_data.omega_star_patches_in_omega, ...
                                                  msh_Ftilde, space_Ftilde, u_0tilde, defeaturing_data.Fp_patches_in_tildeFp);
    error_H1s_boundary_representation(iter) = ...
        defeaturing_error_H1s_boundary_representation(defeaturing_data, msh, space, u, ...
                                                      msh_0, space_0, u_0, msh_Ftilde, space_Ftilde, u_0tilde);

    % 4c) COMPUTE THE Linf DEFEATURING ERROR
    [error_Linf(iter), error_Linf_0(iter), error_Linf_F(iter), error_W1inf(iter), error_W1inf_0(iter), error_W1inf_F(iter)] = ...
        defeaturing_error_Linf(msh_0, space_0, u_0, omega_0, [], ...
                               msh, space, u, defeaturing_data.omega_star_patches_in_omega,...
                               msh_Ftilde, space_Ftilde, u_0tilde, Ftilde, defeaturing_data.Fp_patches_in_tildeFp);

    % 4d) COMPUTE THE Linf DEFEATURING ESTIMATOR
    estimator_Linf(iter) = estimator_H1s(iter) ./ max(abs(log(measure_of_gamma_0(iter))), lambertw(1));  % TODO measure_of_gamma_r
    estimator_W1inf(iter) = estimator_H1s(iter) ./ measure_of_gamma_0(iter);
end


%% Display and save the results
if saveIt
    save(filename, 'epsilon_values', 'error_H1s', 'error_H1s_0', 'error_H1s_F', ...
        'error_H1s_boundary_representation', 'estimator_H1s', 'measure_of_gamma_0', 'measure_of_gamma_r', ...
        'error_Linf', 'error_Linf_0', 'error_Linf_F', 'estimator_Linf', ...
        'error_W1inf', 'error_W1inf_0', 'error_W1inf_F', 'estimator_W1inf')
end
if plotIt
    fig = figure;
    loglog(epsilon_values, error_H1s, '+-r', epsilon_values, estimator_H1s, '+-b', epsilon_values, epsilon_values*0.3, 'k:',...
           epsilon_values, error_Linf, '+-b', epsilon_values, estimator_Linf, '+-c', ...
           epsilon_values, error_W1inf, '+-g')
    hold on
    loglog(epsilon_values, estimator_W1inf, '+-', 'Color', [0 0.5 0]);
    grid on
    legend('Error H1s', 'Estimator H1s', '\epsilon', 'Error Linf', 'Estimator Linf', 'Error W1inf', 'Estimator W1inf', 'Location', 'northwest')
    if saveIt
        saveas(fig, filename);
    end
    %
    fig = figure;
    loglog(epsilon_values, error_H1s, '+-r', epsilon_values, error_H1s_0, '+-g', ...
        epsilon_values, error_H1s_F, '+-c', epsilon_values, estimator_H1s, '+-b', epsilon_values, epsilon_values*0.3, 'k:');
    grid on
    legend('|u-u_0|_{1,\Omega}', '|u-u_0|_{1,\Omega_0}', '|u-u_0|_{1,F}',...
        'Estimator H1', '\epsilon', 'Location', 'northwest')
    if saveIt
        saveas(fig, [filename, '_H1s']);
    end
    %
    fig = figure;
    loglog(epsilon_values, error_Linf, '+-r', epsilon_values, error_Linf_0, '+-g', ...
           epsilon_values, error_Linf_F, '+-c', epsilon_values, estimator_Linf, '+-b', epsilon_values, epsilon_values.^2*2, 'k:', epsilon_values, epsilon_values.^2./abs(log(epsilon_values))*10, 'k--');
    grid on
    legend('|u-u_0|_{\infty,\Omega}', '|u-u_0|_{\infty,\Omega_0}', '|u-u_0|_{\infty,F}',...
        'Estimator Linf', '\epsilon^2', '\epsilon^2*|log(epsilon)|', 'Location', 'northwest')
    if saveIt
        saveas(fig, [filename, '_Linf']);
    end
    %
    fig = figure;
    loglog(epsilon_values, error_W1inf, '+-r', epsilon_values, error_W1inf_0, '+-g', ...
           epsilon_values, error_W1inf_F, '+-c', epsilon_values, estimator_W1inf, '+-b');
    grid on
    legend('|u-u_0|_{W^{1,\infty},\Omega}', '|u-u_0|_{W^{1,\infty},\Omega_0}', '|u-u_0|_{W^{1,\infty},F}',...
        'Estimator W1inf', 'Location', 'northwest')
    if saveIt
        saveas(fig, [filename, '_W1inf']);
    end
    %
    fig = figure;
    loglog(epsilon_values, estimator_H1s./error_Linf, 'r', epsilon_values, estimator_Linf./error_Linf, 'b', epsilon_values, error_W1inf./estimator_W1inf, 'k', epsilon_values, estimator_H1s./error_H1s, 'r:');
    grid on
    legend('Efficiency Linf with estimator H1s', 'Efficiency Linf with estimator Linf', 'Efficiency W1inf estimator W1inf', 'Efficiency H1s estimator H1s')
    if saveIt
        saveas(fig, [filename, '_eff']);
    end
end


%% Auxiliary functions
function [srf_0, srf, srf_F, srf_Ftilde] = build_geometry(epsilon)
    extension_factor = 4; 

    srf(1) = nrb4surf([0, 0], [0.5 - epsilon / 2, 0], [0, 1], [0.5 - epsilon / 2, 1]);
    srf(1) = nrbkntins(srf(1), {(1 - extension_factor * epsilon) / (1 - epsilon), ...
                                 1 - (extension_factor - 1) * epsilon / 2});
    
    srf(2) = nrb4surf([0.5 - epsilon / 2, 0], [0.5 - epsilon / 4, 0], ...
                      [0.5 - epsilon / 2, 1], [0.5 - epsilon / 4, 1]);
    srf(2) = nrbkntins(srf(2), {0.5, 1 - (extension_factor - 1) * epsilon / 2});
    
    srf(3) = nrb4surf([0.5 - epsilon / 4, 0], [0.5 + epsilon / 2, 0], ...
                      [0.5 - epsilon / 4, 1], [0.5 + epsilon / 2, 1]);
    srf(3) = nrbkntins(srf(3), {0.5, 1 - (extension_factor - 1) * epsilon / 2});
    
    srf(4) = nrb4surf([0.5 + epsilon / 2, 0], [1, 0], [0.5 + epsilon / 2, 1], [1, 1]);
    srf(4) = nrbkntins(srf(4), {1 - (1 - extension_factor * epsilon) / (1 - epsilon), ...
                                1 - (extension_factor - 1) * epsilon / 2});
    
    srf(5) = nrb4surf([0.5 - epsilon / 2, 1], [0.5 - epsilon / 4, 1], ...
                      [0.5 - epsilon / 2, 1 + epsilon / 4], [0.5 - epsilon / 4, 1 + epsilon / 4]);
    srf(5) = nrbkntins(srf(5), {0.5, 0.5});
    
    srf(6) = nrb4surf([0.5 - epsilon / 2, 1 + epsilon / 4], [0.5 - epsilon / 4, 1 + epsilon / 4], ...
                      [0.5 - epsilon / 2, 1 + epsilon], [0.5, 1 + epsilon / 2]);
    srf(6) = nrbkntins(srf(6), {0.5, 0.5});
    
    srf(7) = nrb4surf([0.5 - epsilon / 4, 1 + epsilon / 4], [0.5 - epsilon / 4, 1], ...
                      [0.5, 1 + epsilon / 2], [0.5 + epsilon / 2, 1]);
    srf(7) = nrbkntins(srf(7), {0.5, 0.5});
    
    srf(8) = nrb4surf([0.5 + epsilon / 4, 1 + 3 * epsilon / 4], [0.5 + epsilon / 2, 1 + 3 * epsilon / 4], ...
                      [0.5 + epsilon / 4, 1 + epsilon], [0.5 + epsilon / 2, 1 + epsilon]);
    srf(8) = nrbkntins(srf(8), {0.5, 0.5});
    
    srf(9) = nrb4surf([0.5 - epsilon / 2, 1 + epsilon], [0.5, 1 + epsilon / 2], ...
                      [0.5 + epsilon / 4, 1 + epsilon], [0.5 + epsilon / 4, 1 + 3 * epsilon / 4]);
    srf(9) = nrbkntins(srf(9), {0.5, 0.5});
    
    srf(10) = nrb4surf([0.5, 1 + epsilon / 2], [0.5 + epsilon / 4, 1 + 3 * epsilon / 4], ...
                       [0.5 + epsilon / 2, 1], [0.5 + epsilon / 2, 1 + 3 * epsilon / 4]);
    srf(10) = nrbkntins(srf(10), {0.5, 0.5});

    srf_0 = srf(1:4);
    srf_F = srf(5:7);
    srf_Ftilde = srf(5:10);
    srf = srf(1:7);
end

function [problem_data, problem_data_0, problem_data_Ftilde] = set_boundary_conditions(problem_data)
    problem_data_0 = problem_data;
    problem_data_Ftilde = problem_data;
    problem_data_Ftilde = rmfield(problem_data_Ftilde, 'h');
    
    % Exact problem
    problem_data.nmnn_sides = [1 3 6 8:12]; 
    problem_data.drchlt_sides = [2 4 5 7];

    % Simplified problem
    problem_data_0.nmnn_sides = [1 3 5 7 8 10];
    problem_data_0.drchlt_sides = [2 4 6 9];
    
    % Extension problem
    problem_data_Ftilde.nmnn_sides = [1 3 5:8]; 
    problem_data_Ftilde.drchlt_sides = [2 4]; 
end

function defeaturing_data = set_defeaturing_data(problem_data, problem_data_0, problem_data_F)
    defeaturing_data.omega_star_patches_in_omega = 1:4;
    defeaturing_data.Fp_patches_in_tildeFp = 1:3;

    defeaturing_data.gamma_0p_sides_in_omega0 = [5 7]; 
    defeaturing_data.gamma_0p_sides_in_tildeFp = [2 4]; 

    defeaturing_data.gamma_r_sides_in_omega = [11 12];
    defeaturing_data.gamma_r_sides_in_tildeFp.patch = [2 3];
    defeaturing_data.gamma_r_sides_in_tildeFp.local_side_in_patch = [4 4];

    defeaturing_data = decompose_into_single_defeaturing_terms(defeaturing_data, problem_data, problem_data_0, problem_data_F);
end
