%% Upper and lower bounds of abundance
clc, clear

n = 50;
sigma = 4;  % Fixed sigma for Toeplitz matrix
k = 0:n-1;
num_repeats = 100;  % Number of repetitions

% Define 4 different sigma_x values
sigma_x_values = [0, 1, 2, 3];
colors = ['r', 'g', 'b', 'm']; % Different colors
markers = ['o', 's', '^', 'd']; % Different markers

% Generate fixed Toeplitz matrix K
first_row = exp(-(k.^2)/(4*sigma^2));
K = toeplitz(first_row);     % diag(K) = 1

% Initialize storage arrays
all_max_real_eigenvalues = zeros(num_repeats, length(sigma_x_values));
average_max_real_eigenvalues = zeros(1, length(sigma_x_values));

% Store eigenvalues data from three random trials for plotting
selected_trials = sort(randperm(num_repeats, 1)); % Randomly select 1 trials
eigenvalues_data = cell(1, length(sigma_x_values)); % 1 trials × 4 sigma_x

% Multiple repeated experiments
for repeat = 1:num_repeats
    for i = 1:length(sigma_x_values)
        sigma_x = sigma_x_values(i);
        
        % Generate diagonal matrix X
        X = zeros(n,n);
        for j = 1:n
            X(j,j) = 1 + sigma_x * randn();
        end
        
        % Calculate M matrix and its eigenvalues
        M = X*K;
        eigenvalues = eig(M);
        real_parts = real(eigenvalues);
        
        % Find maximum real part of eigenvalues
        max_real = max(real_parts);
        all_max_real_eigenvalues(repeat, i) = max_real;
        
        % Store data if this is one of the selected trials
        if ismember(repeat, selected_trials)
            trial_idx = find(selected_trials == repeat);
            eigenvalues_data{trial_idx, i} = [real_parts, imag(eigenvalues)];
        end
    end
end

% Calculate averages
average_max_real_eigenvalues = mean(all_max_real_eigenvalues, 1);

% Plot eigenvalue distribution from three trials and average lines
figure
hold on

% Plot eigenvalues from three selected trials
for trial = 1:1
    for i = 1:length(sigma_x_values)
        sigma_x = sigma_x_values(i);
        data = eigenvalues_data{trial, i};
        
        % Plot eigenvalue distribution
        plot(data(:,1), data(:,2), [colors(i) markers(i)], ...
             'MarkerSize', 4, 'LineWidth', 1, ...
             'DisplayName', ['\sigma_x = ' num2str(sigma_x)]);
    end
end

% Remove duplicate legends - only keep one entry per sigma_x
h = zeros(4, 1);
for i = 1:length(sigma_x_values)
    h(i) = plot(NaN, NaN, [colors(i) markers(i)], ...
                'MarkerSize', 6, 'LineWidth', 1.5, ...
                'DisplayName', ['\sigma_x = ' num2str(sigma_x_values(i))]);
end

% Draw vertical dashed lines for average maximum real eigenvalues
for i = 1:length(sigma_x_values)
    x_line = average_max_real_eigenvalues(i);
    y_limits = ylim;
    plot([x_line, x_line], y_limits, '--', 'Color', colors(i), ...
         'LineWidth', 2, 'HandleVisibility', 'off');
    
    % Add text annotation
    text(x_line, y_limits(2) - 0.05*diff(y_limits), ...
         sprintf('Avg=%.1f', x_line), ...
         'Color', colors(i), 'FontSize', 10, ...
         'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'top');
end

xlabel('Real Part (Re(\lambda))', 'FontSize', 12);
ylabel('Imaginary Part (Im(\lambda))', 'FontSize', 12);
legend(h, 'Location', 'best');
grid on;
hold off;

% Display statistical results
fprintf('Statistical Results (%d repetitions):\n', num_repeats);
fprintf('σ_x\tAverage\tStd Dev\tMin\tMax\n');
for i = 1:length(sigma_x_values)
    data = all_max_real_eigenvalues(:,i);
    fprintf('%.1f\t%.4f\t%.4f\t%.4f\t%.4f\n', ...
            sigma_x_values(i), mean(data), std(data), min(data), max(data));
end

fprintf('\nSelected trials for plotting: %s\n', mat2str(selected_trials));