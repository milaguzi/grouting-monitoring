%% plot_grouting_process_focus.m
% Focused 3D visualization of the grouting process.
%
% Goal:
%   Show only the low-resistivity anomaly caused by grouting.
%   Hide background model elements and weak changes.
%
% Input:
%   eidors_standard_diff_result.mat
%
% Output:
%   figures/grouting_process_focus_t*.png
%   figures/grouting_process_focus.gif
%   grouting_process_focus_result.mat

clear;
clc;

%% 1. Paths
filepath1 = 'D:\new_modle\';
cd(filepath1)

out_dir = fullfile(filepath1, 'figures');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

%% 2. Display mode
mode_type = 'cumulative';
make_gif = true;

% If true, each frame shows the cumulative anomaly up to the current time.
% This makes the injection process easier to read visually.
show_cumulative_union = true;

%% 3. Load inversion result
load(fullfile(filepath1, 'eidors_standard_diff_result.mat'), ...
    'fmdl', 'dsigma_cum', 'dsigma_inc', 'sigma0', 'rho0');

nodes = fmdl.nodes;
elems = fmdl.elems;
Nelem = size(elems, 1);

elem_center = ...
    (nodes(elems(:,1),:) + ...
     nodes(elems(:,2),:) + ...
     nodes(elems(:,3),:) + ...
     nodes(elems(:,4),:)) / 4;

x = elem_center(:,1);
y = elem_center(:,2);
z = elem_center(:,3);

x_all = [min(x), max(x)];
y_all = [min(y), max(y)];
z_all = [min(z), max(z)];

%% 4. Choose cumulative or incremental result
switch lower(mode_type)
    case 'cumulative'
        dsigma_all = dsigma_cum;
        time_labels = {'0-1 min', '0-2 min', '0-3 min'};
        title_prefix = 'Grouting cumulative process';
    case 'incremental'
        dsigma_all = dsigma_inc;
        time_labels = {'0-1 min', '1-2 min', '2-3 min'};
        title_prefix = 'Grouting incremental process';
    otherwise
        error('mode_type must be cumulative or incremental.');
end

% Conductivity increase corresponds to resistivity decrease.
drho_all = - dsigma_all ./ (sigma0^2);

fprintf('rho0 = %.6f Ohm*m\n', rho0);
fprintf('drho range = %.6e ~ %.6e Ohm*m\n', min(drho_all(:)), max(drho_all(:)));

%% 5. Focus region around the likely grouting zone
% Adjust these if the reconstructed anomaly is clipped too strongly.
use_roi = true;
x_roi = [0.20, 1.80];
y_roi = [0.20, 1.80];
z_roi = [-0.75, -0.02];

ROI = ...
    x >= x_roi(1) & x <= x_roi(2) & ...
    y >= y_roi(1) & y <= y_roi(2) & ...
    z >= z_roi(1) & z <= z_roi(2);

if ~use_roi
    ROI = true(Nelem, 1);
end

%% 6. Threshold settings
% Keep the strongest negative drho elements in the ROI.
% A percentile threshold is more robust than one fixed value for different runs.
percentile_levels = [8, 10, 12];  % lower means stricter
min_component_elems = 12;

% Optional seed near injection point. Used only when a component is nearby.
inlet_xyz = [1.0, 1.0, -0.30];
inlet_search_radius = 0.55;

%% 7. Figure style
anomaly_color = [0.00, 0.85, 0.90];
anomaly_alpha = 0.96;
edge_color = 'none';

axis_color = [0.45, 0.45, 0.45];
grid_alpha = 0.16;

view_az = 38;
view_el = 20;

gif_file = fullfile(out_dir, 'grouting_process_focus.gif');
result = struct();
selected_union = false(Nelem, 1);

%% 8. Render frames
for k = 1:3
    tt = k + 1;
    drho = drho_all(:, tt);

    selected = select_negative_anomaly( ...
        drho, ROI, percentile_levels(k));

    selected = keep_useful_components( ...
        elems, elem_center, selected, ...
        inlet_xyz, inlet_search_radius, min_component_elems);

    if show_cumulative_union
        selected_union = selected_union | selected;
        selected_plot = selected_union;
    else
        selected_plot = selected;
    end

    fprintf('%s: selected elements = %d\n', time_labels{k}, nnz(selected_plot));

    fig = figure('Color', 'w', 'Position', [60, 80, 1500, 760]);
    ax = axes('Parent', fig);
    hold(ax, 'on');

    if nnz(selected_plot) >= 4
        boundary_faces = boundary_faces_from_tets(elems(selected_plot,:));

        patch('Parent', ax, ...
              'Vertices', nodes, ...
              'Faces', boundary_faces, ...
              'FaceColor', anomaly_color, ...
              'EdgeColor', edge_color, ...
              'FaceAlpha', anomaly_alpha);
    end

    plot3(ax, inlet_xyz(1), inlet_xyz(2), inlet_xyz(3), 'kp', ...
        'MarkerSize', 12, 'MarkerFaceColor', [1.0, 0.85, 0.05], ...
        'LineWidth', 1.0);

    xlabel(ax, 'X (m)');
    ylabel(ax, 'Y (m)');
    zlabel(ax, 'Z (m)');

    xlim(ax, x_all);
    ylim(ax, y_all);
    zlim(ax, z_all);

    grid(ax, 'on');
    box(ax, 'on');
    axis(ax, 'vis3d');
    daspect(ax, [1 1 0.75]);
    view(ax, view_az, view_el);

    set(ax, ...
        'Color', 'w', ...
        'XColor', axis_color, ...
        'YColor', axis_color, ...
        'ZColor', axis_color, ...
        'GridAlpha', grid_alpha, ...
        'LineWidth', 0.8);

    camlight(ax, 'headlight');
    lighting(ax, 'gouraud');
    material(ax, 'dull');

    title(ax, sprintf('%s: %s', title_prefix, time_labels{k}), ...
        'FontWeight', 'normal');

    hold(ax, 'off');

    png_file = fullfile(out_dir, sprintf('grouting_process_focus_t%d.png', k));
    print(fig, png_file, '-dpng', '-r220');

    if make_gif
        frame = getframe(fig);
        [A, map] = rgb2ind(frame2im(frame), 256);
        if k == 1
            imwrite(A, map, gif_file, 'gif', 'LoopCount', Inf, 'DelayTime', 0.9);
        else
            imwrite(A, map, gif_file, 'gif', 'WriteMode', 'append', 'DelayTime', 0.9);
        end
    end

    result(k).time_label = time_labels{k};
    result(k).percentile_level = percentile_levels(k);
    result(k).selected = selected_plot;
    result(k).png_file = png_file;

    close(fig);
end

save(fullfile(filepath1, 'grouting_process_focus_result.mat'), ...
    'result', 'percentile_levels', 'x_roi', 'y_roi', 'z_roi', ...
    'inlet_xyz', 'show_cumulative_union', '-v7.3');

fprintf('\nSaved figures to: %s\n', out_dir);
fprintf('Saved GIF: %s\n', gif_file);

%% Local functions
function selected = select_negative_anomaly(drho, ROI, percentile_level)
    values = drho(ROI);
    values = values(isfinite(values));

    if isempty(values)
        selected = false(size(drho));
        return;
    end

    sorted_values = sort(values, 'ascend');
    idx = max(1, round(numel(sorted_values) * percentile_level / 100));
    threshold = sorted_values(idx);

    selected = ROI & isfinite(drho) & drho <= threshold;

    fprintf('percentile %.1f%% threshold = %.6e Ohm*m\n', ...
        percentile_level, threshold);
end

function selected_out = keep_useful_components( ...
    elems, elem_center, selected, inlet_xyz, inlet_radius, min_component_elems)

    Nelem = size(elems, 1);
    sel_ids = find(selected);

    if isempty(sel_ids)
        selected_out = selected;
        return;
    end

    sel_elems = elems(sel_ids,:);

    faces = [
        sel_elems(:,[1 2 3]);
        sel_elems(:,[1 2 4]);
        sel_elems(:,[1 3 4]);
        sel_elems(:,[2 3 4])
    ];

    owner = [sel_ids; sel_ids; sel_ids; sel_ids];
    faces_sorted = sort(faces, 2);
    [~,~,ic] = unique(faces_sorted, 'rows');
    face_groups = accumarray(ic, (1:numel(ic))', [], @(v){v});

    edge_i = [];
    edge_j = [];

    for g = 1:numel(face_groups)
        rows = face_groups{g};
        if numel(rows) == 2
            edge_i(end+1,1) = owner(rows(1)); %#ok<AGROW>
            edge_j(end+1,1) = owner(rows(2)); %#ok<AGROW>
        end
    end

    if isempty(edge_i)
        selected_out = selected;
        return;
    end

    G = graph(edge_i, edge_j, [], Nelem);
    comp = conncomp(G);
    comp_ids = comp(sel_ids);
    unique_comp = unique(comp_ids);

    keep = false(size(unique_comp));
    comp_size = zeros(size(unique_comp));
    comp_dist = zeros(size(unique_comp));

    for i = 1:numel(unique_comp)
        cid = unique_comp(i);
        ids = sel_ids(comp_ids == cid);
        comp_size(i) = numel(ids);
        d = sqrt(sum((elem_center(ids,:) - inlet_xyz).^2, 2));
        comp_dist(i) = min(d);
        keep(i) = comp_size(i) >= min_component_elems;
    end

    near = keep & comp_dist <= inlet_radius;

    if any(near)
        chosen = unique_comp(near);
    else
        valid = keep;
        if ~any(valid)
            [~, imax] = max(comp_size);
            chosen = unique_comp(imax);
        else
            chosen = unique_comp(valid);
        end
    end

    selected_out = false(Nelem, 1);
    for i = 1:numel(chosen)
        selected_out(sel_ids(comp_ids == chosen(i))) = true;
    end
end

function boundary_faces = boundary_faces_from_tets(selected_elems)
    faces = [
        selected_elems(:,[1 2 3]);
        selected_elems(:,[1 2 4]);
        selected_elems(:,[1 3 4]);
        selected_elems(:,[2 3 4])
    ];

    faces_sorted = sort(faces, 2);
    [unique_faces, ~, ic] = unique(faces_sorted, 'rows');
    face_count = accumarray(ic, 1);

    boundary_faces = unique_faces(face_count == 1, :);
end
