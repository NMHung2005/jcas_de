function [best_w_vec, best_cost_history] = optimize_DE(objective_func, M, de_params, variant, initial_solution)

pop_size = de_params.pop_size; % Kích thước quần thể
max_gens = de_params.max_gens; % Số thế hệ tối đa
dim = 2 * M;                   % Số chiều (phần thực + phần ảo)

% --- Tham số cho các biến thể ---
if strcmpi(variant, 'jDE')
    % --- Tham số cho jDE (thuần túy) ---
    F_pop = ones(pop_size, 1) * 0.5;
    CR_pop = ones(pop_size, 1) * 0.9;
    tau1 = 0.1;
    tau2 = 0.1;
elseif strcmpi(variant, 'hybrid_bjr')
    % --- Tham số cho biến thể lai ghép ---
    % 1. Tham số cho best/2 và rand-to-best
    F = de_params.F;
    CR = de_params.CR;
    % 2. Tham số cho jDE
    F_pop = ones(pop_size, 1) * 0.5;
    CR_pop = ones(pop_size, 1) * 0.9;
    tau1 = 0.1;
    tau2 = 0.1;
else
    % --- Tham số cho các biến thể cổ điển khác ---
    F = de_params.F;
    CR = de_params.CR;
end

% --- Mảng lưu lịch sử hội tụ ---
best_cost_history = zeros(max_gens, 1);

% --- Định nghĩa không gian tìm kiếm ---
lower_bound = -1 * ones(1, dim);
upper_bound =  1 * ones(1, dim);

% 1. KHỞI TẠO QUẦN THỂ
% Tạo ngẫu nhiên các vector trọng số trong không gian tìm kiếm
population = lower_bound + rand(pop_size, dim) .* (upper_bound - lower_bound);

% (Cải tiến) Nếu có giải pháp ban đầu được cung cấp, hãy đưa nó vào quần thể
if nargin > 4 && ~isempty(initial_solution)
    fprintf('Tich hop giai phap ban dau vao quan the DE.\n');
    population(1, :) = initial_solution;
end

% Đánh giá độ lỗi ban đầu cho từng cá thể
costs = zeros(pop_size, 1);
for i = 1:pop_size
    costs(i) = objective_func(population(i, :));
end

% 2. VÒNG LẶP TỐI ƯU
fprintf('Bat dau toi uu bang DE (bien the: %s)...\n', variant);
for gen = 1:max_gens
    % Tìm cá thể tốt nhất của thế hệ hiện tại (cần cho các biến thể 'best' và 'rand-to-best')
    [~, best_idx_pop] = min(costs);
    best_vector = population(best_idx_pop, :);

    if strcmpi(variant, 'hybrid_bjr')
        % --- LOGIC CHO BIẾN THỂ LAI GHÉP 1:2:7 ---
        num_best2 = round(0.1 * pop_size);
        num_jDE = round(0.2 * pop_size);
        % num_randtobest là phần còn lại (70%)

        shuffled_indices = randperm(pop_size);

        for k = 1:pop_size
            i = shuffled_indices(k);
            indices = 1:pop_size;
            indices(i) = [];

            % --- Lựa chọn và áp dụng chiến lược dựa trên tỉ lệ ---
            if k <= num_best2
                % --- Chiến lược 1: best/2/bin (10%) ---
                r = indices(randperm(length(indices), 4));
                mutant_vector = best_vector + F * (population(r(1), :) - population(r(2), :)) + F * (population(r(3), :) - population(r(4), :));
                
                % Xử lý biên
                mutant_vector = max(mutant_vector, lower_bound);
                mutant_vector = min(mutant_vector, upper_bound);
                
                % Lai ghép
                trial_vector = population(i, :);
                j_rand = randi(dim);
                for j = 1:dim
                    if rand() < CR || j == j_rand
                        trial_vector(j) = mutant_vector(j);
                    end
                end
                
                % Lựa chọn
                trial_cost = objective_func(trial_vector);
                if trial_cost < costs(i)
                    population(i, :) = trial_vector;
                    costs(i) = trial_cost;
                end

            elseif k <= (num_best2 + num_jDE)
                % --- Chiến lược 2: jDE (20%) ---
                F_i = F_pop(i);
                CR_i = CR_pop(i);
                if rand() < tau1, F_i = 0.1 + rand() * 0.9; end
                if rand() < tau2, CR_i = rand(); end
                
                r = indices(randperm(length(indices), 3));
                mutant_vector = population(r(1), :) + F_i * (population(r(2), :) - population(r(3), :));
                
                mutant_vector = max(mutant_vector, lower_bound);
                mutant_vector = min(mutant_vector, upper_bound);
                
                trial_vector = population(i, :);
                j_rand = randi(dim);
                for j = 1:dim
                    if rand() < CR_i || j == j_rand
                        trial_vector(j) = mutant_vector(j);
                    end
                end
                
                trial_cost = objective_func(trial_vector);
                if trial_cost < costs(i)
                    population(i, :) = trial_vector;
                    costs(i) = trial_cost;
                    F_pop(i) = F_i;
                    CR_pop(i) = CR_i;
                end
            else
                % --- Chiến lược 3: rand-to-best/1/bin (70%) ---
                r = indices(randperm(length(indices), 2));
                mutant_vector = population(i, :) + F * (best_vector - population(i, :)) + F * (population(r(1), :) - population(r(2), :));

                % Xử lý biên
                mutant_vector = max(mutant_vector, lower_bound);
                mutant_vector = min(mutant_vector, upper_bound);

                % Lai ghép
                trial_vector = population(i, :);
                j_rand = randi(dim);
                for j = 1:dim
                    if rand() < CR || j == j_rand
                        trial_vector(j) = mutant_vector(j);
                    end
                end

                % Lựa chọn
                trial_cost = objective_func(trial_vector);
                if trial_cost < costs(i)
                    population(i, :) = trial_vector;
                    costs(i) = trial_cost;
                end
            end
        end
    else
        % --- LOGIC GỐC CHO CÁC BIẾN THỂ ĐƠN LẺ ---
        for i = 1:pop_size
            % --- Đột biến (Mutation) ---
            % Chọn các cá thể ngẫu nhiên r1, r2, ... (khác i)
            indices = 1:pop_size;
            indices(i) = []; % Loại bỏ chỉ số của cá thể hiện tại
            
            switch variant
                case 'jDE'
                    % --- jDE: Cập nhật F và CR cho cá thể i ---
                    F_i = F_pop(i);
                    CR_i = CR_pop(i);
                    
                    if rand() < tau1
                        F_i = 0.1 + rand() * 0.9; % F trong khoảng [0.1, 1.0]
                    end
                    if rand() < tau2
                        CR_i = rand(); % CR trong khoảng [0, 1]
                    end
    
                    % --- Đột biến (sử dụng F_i vừa cập nhật) ---
                    % Chiến lược đột biến cho jDE thường là 'rand/1'
                    r = indices(randperm(length(indices), 3));
                    mutant_vector = population(r(1), :) + F_i * (population(r(2), :) - population(r(3), :));
                    
                    % Xử lý nếu vượt ngoài không gian tìm kiếm
                    mutant_vector = max(mutant_vector, lower_bound);
                    mutant_vector = min(mutant_vector, upper_bound);
                    
                    % --- Lai ghép (sử dụng CR_i vừa cập nhật) ---
                    trial_vector = population(i, :);
                    j_rand = randi(dim);
                    for j = 1:dim
                        if rand() < CR_i || j == j_rand
                            trial_vector(j) = mutant_vector(j);
                        end
                    end
            
                    % --- Lựa chọn ---
                    trial_cost = objective_func(trial_vector);
                    if trial_cost < costs(i)
                        population(i, :) = trial_vector;
                        costs(i) = trial_cost;
                        
                        % Nếu thành công, giữ lại F và CR mới
                        F_pop(i) = F_i;
                        CR_pop(i) = CR_i;
                    end
                    
                    % Bỏ qua phần xử lý chung bên dưới và đi tới cá thể tiếp theo
                    continue;
    
                % case 'rand/1/bin'
                %     r = indices(randperm(length(indices), 3));
                %     mutant_vector = population(r(1), :) + F * (population(r(2), :) - population(r(3), :));
                
                % case 'best/1/bin'
                %     r = indices(randperm(length(indices), 2));
                %     mutant_vector = best_vector + F * (population(r(1), :) - population(r(2), :));
    
                case 'rand-to-best/1/bin'
                    r = indices(randperm(length(indices), 2));
                    mutant_vector = population(i, :) + F * (best_vector - population(i, :)) + F * (population(r(1), :) - population(r(2), :));
    
                % case 'rand/2/bin'
                %     r = indices(randperm(length(indices), 5));
                %     mutant_vector = population(r(1), :) + F * (population(r(2), :) - population(r(3), :)) + F * (population(r(4), :) - population(r(5), :));
    
                case 'best/2/bin'
                    r = indices(randperm(length(indices), 4));
                    mutant_vector = best_vector + F * (population(r(1), :) - population(r(2), :)) + F * (population(r(3), :) - population(r(4), :));
                
                otherwise
                    error('Bien the DE "%s" khong duoc ho tro.', variant);
            end
            
            % Xử lý nếu vượt ngoài không gian tìm kiếm
            mutant_vector = max(mutant_vector, lower_bound);
            mutant_vector = min(mutant_vector, upper_bound);
            
            % --- Lai ghép (Crossover) ---
            trial_vector = population(i, :);
            j_rand = randi(dim);
            for j = 1:dim
                if rand() < CR || j == j_rand
                    trial_vector(j) = mutant_vector(j);
                else
                    trial_vector(j) = population(i, j);
                end
            end
            
            % --- Lựa chọn (Selection) ---
            trial_cost = objective_func(trial_vector);
            if trial_cost < costs(i)
                population(i, :) = trial_vector;
                costs(i) = trial_cost;
            end
        end
    end
    
    % Ghi lại và hiển thị tiến trình
    best_cost_history(gen) = min(costs);
    if mod(gen, 10) == 0
        fprintf('The he %d, Sai so tot nhat: %f\n', gen, best_cost_history(gen));
    end
end

% 3. TRẢ VỀ KẾT QUẢ TỐT NHẤT
[~, best_idx] = min(costs);
best_w_vec = population(best_idx, :);
fprintf('DE (%s) hoan thanh! Sai so cuoi cung: %f\n', variant, min(costs));

end
