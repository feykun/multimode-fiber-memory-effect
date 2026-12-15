%% Encoding radial correlations in multimode fibers
% Sarp Feykun Sener | ECOS Lab, Bilkent University, UNAM (2023)
% Companion simulation to Section 23 of the optical imaging roadmap (2024).
%
% Run this script section by section or all at once. The original workflow
% is retained: LP modes -> transmission matrix -> memory operator ->
% eigenstates -> correlations and speckle plots.
% All lengths are in micrometers; translations are integer pixels.

clearvars; close all; clc;

%% 1. Fiber and simulation parameters
N = 2^12;                 % Total number of spatial pixels (64 x 64)
gridSize = sqrt(N);
n_Core = 1.468;
n_Cladding = 1.451;
core_radius = 25;         % um
lambda = 1;               % um
fiber_L = 1e5;            % um (10 cm)
pixel_size = 1;           % um/pixel; original spatial grid
include_negative_l = false; % false: original 159-mode model

jmax = 10;
jlist = 0:jmax;
shift_val = 1;            % Actual displacement in pixels (not array index)
v = 130;                  % Eigenvector index, ascending eigenvalue order
% Try shift_val = 5 for correlation recovery at a larger displacement.
% Set v = [] to automatically select the largest eigenvalue.
param = 0;                % Phase used in Hermitian memory operator (rad)
rng(1);                   % Reproducible random input
save_figures = false;    % Export plots as PNG files in figures/
% Plot styling is independent of the optical model.
encoded_color = [0.06 0.42 0.62];
random_color = [0.40 0.43 0.47];
selected_color = [0.81 0.29 0.12];

%% 2. Calculate normalized LP modes
% Columns of M are sampled complex fields of the guided fiber modes.
[LP_Norm, constants] = generate_fiber_modes(core_radius, lambda, n_Core, ...
    n_Cladding, gridSize, pixel_size, include_negative_l);
M = LP_Norm.';            % Nonconjugating transpose, as in original code
m = size(M,2);
beta_arr = constants(:,4);
V_number = 2*pi*core_radius/lambda*sqrt(n_Core^2-n_Cladding^2);
fprintf('V-number = %.4f | %d simulated modes | %d x %d pixels\n', ...
    V_number, m, gridSize, gridSize);
G = M'*M;
fprintf('Modal Gram deviation ||M''M-I||_F = %.3g\n', norm(G-eye(m),'fro'));

%% 3. Define the transmission matrix using Hadamard input patterns
% Each normalized Hadamard column is an incident field. Project it onto
% the guided modes, apply the propagation phases, and reconstruct the
% output field. TM contains these output fields as columns. Multiplying
% by H' converts from the Hadamard input basis to the spatial pixel basis.
H = hadamard(N)/sqrt(N);
propagation_term = exp(1i*beta_arr'*fiber_L);
TM = complex(zeros(N,N));
for i = 1:N
    H_ = reshape(H(:,i),[gridSize gridSize]);
    C1 = H_(:)'*M;
    C2 = C1.*propagation_term;
    TM(:,i) = M*C2';
    if mod(i,256)==0 || i==N
        fprintf('Calculating TM: %d / %d input patterns\n',i,N);
    end
end
T1 = TM*H';
clear H TM; % T1 is the full spatial transmission matrix.

%% 4. Construct the translated matrices and memory operator
% For a circular shift P_j along the first image dimension,
% T2 = P_j*T1*P_j'. Project both matrices onto the fiber-mode basis.
% Q0 = pinv(T1M)*T2M at the chosen displacement.
% Q = (exp(i*param)*Q0 + exp(-i*param)*Q0')/2.
% The eigenstates of Q maximize the phase-selected real overlap in the
% unitary/orthonormal limit, not the general normalized correlation magnitude.
assert(any(jlist==0),'The main script requires zero in jlist.');
opts = struct('eigen_index',v,'phase',param,'return_full_T2',false);
[Q, ~, C, result] = encode_radial_memory(T1, M, shift_val, jlist, false, opts);
T1M = result.T1M;
T2M = result.T2M;
Q0 = result.Q0;
V = result.V;
a = result.eigenvalues;
v = result.eigen_index;
C_R = result.C_R;
u2real = result.u2real;
u2Rreal = result.u2Rreal;
shift_idx = result.target_index;
fprintf('Encoded shift: %d px = %.3f um | eigenvector %d\n', ...
    shift_val, shift_val*pixel_size, v);
fprintf('Correlation at encoded shift: %.4f (random: %.4f)\n', ...
    C(shift_idx), C_R(shift_idx));
if ismember(0,jlist)
    assert(abs(C(jlist==0)-1)<1e-9, 'Zero-shift correlation must be one.');
end

%% 5. Eigenstate diagnostics and participation number
% PN quantifies the number of significantly occupied modal coefficients.
% It ranges from 1 to m for normalized vectors in this coefficient basis.
pn = sum(abs(V).^2,1).^2 ./ sum(abs(V).^4,1);
% Also calculate the correlation of every eigenstate at the target shift.
% The eigenvalue is a phase-sensitive operator score; it is not C itself.
U_all = T1M*V;
U_shift_all = T2M(:,:,shift_idx)*V;
den_all = sqrt(sum(abs(U_all).^2,1).*sum(abs(U_shift_all).^2,1));
C_target_all = abs(sum(conj(U_all).*U_shift_all,1))./den_all;
C_target_all(den_all==0) = NaN;
C_target_all(C_target_all>1) = 1;
figure('Name','Eigenstate diagnostics','Color','w','Position',[80 100 1050 430]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
plot(1:m,a,'Color',encoded_color,'LineWidth',1.8); hold on;
scatter(v,a(v),65,selected_color,'filled','MarkerEdgeColor','w'); hold off;
xlabel('Eigenstate index (ascending eigenvalue)'); ylabel('Eigenvalue of Q');
title('Memory operator spectrum'); grid on;
set(gca,'FontSize',12,'Box','off','GridAlpha',0.15);
nexttile;
scatter(pn,C_target_all,22,a,'filled'); hold on;
xline(m/2,':','Random-state scale','HandleVisibility','off');
scatter(pn(v),C_target_all(v),80,selected_color,'filled','MarkerEdgeColor','k'); hold off;
xlabel('Participation number'); ylabel('Field correlation at target');
title(sprintf('Selected eigenstate: %d',v));
xlim([0 m]); ylim([0 1.03]); grid on;
colormap(gca,parula(256)); cb=colorbar; cb.Label.String='Eigenvalue of Q';
set(gca,'FontSize',12,'Box','off','GridAlpha',0.15);

%% 6. Output speckles at representative translations
% Show zero shift, the minimum encoded-state correlation before the target
% (if available), and the target. For a one-pixel target only two columns
% are needed. Images are reconstructed from projected modal coefficients.
% One shared intensity scale per row preserves brightness changes with shift.
assert(any(jlist==0),'Include zero in jlist to display reference speckles.');
zero_idx = find(jlist==0,1);
intermediate = find(jlist>min(0,shift_val) & jlist<max(0,shift_val));
show_idx = [zero_idx shift_idx];
if ~isempty(intermediate)
    [~,imin] = min(C(intermediate));
    show_idx = [zero_idx intermediate(imin) shift_idx];
end
show_idx = unique(show_idx,'stable');
nshow = numel(show_idx);
figure('Name','Output speckles','Color','w','Position',[100 100 max(730,310*nshow) 610]);
tiledlayout(2,nshow,'TileSpacing','compact','Padding','compact');
fields = {u2real,u2Rreal};
curves = {C,C_R}; labels = {'Encoded eigenstate','Random input'};
for row = 1:2
    Irow = abs(fields{row}(:,show_idx)).^2;
    Imax = max(max(Irow(:)),eps);
    for col = 1:nshow
        idx = show_idx(col);
        ax = nexttile;
        intensity = reshape(Irow(:,col),gridSize,gridSize)/Imax;
        coords = ((1:gridSize)-gridSize/2)*pixel_size;
        imagesc(coords,coords,intensity,[0 1]); axis image;
        set(ax,'XTick',[],'YTick',[],'FontSize',11);
        title(sprintf('r/a = %.3f | C = %.2f',jlist(idx)*pixel_size/core_radius,curves{row}(idx)));
        if col==1, ylabel(labels{row}); end
        if col==nshow, cb=colorbar; cb.Label.String='Relative intensity'; end
    end
end
colormap(hot(256));

%% 7. Radial correlation curves
% C = |U1'*U2| / (||U1|| ||U2||), calculated in the original projected
% modal coefficient basis. This is field correlation, not intensity
% correlation. Translations are plotted in calibrated physical units.
x_range = jlist*pixel_size/core_radius;
target_x = shift_val*pixel_size/core_radius;
figure('Name','Radial correlation','Color','w','Position',[100 100 780 490]);
plot(x_range,C,'-o','Color',encoded_color,'LineWidth',2.2, ...
    'MarkerFaceColor',encoded_color,'MarkerSize',5); hold on;
plot(x_range,C_R,'--s','Color',random_color,'LineWidth',1.6, ...
    'MarkerFaceColor','w','MarkerSize',5);
xline(target_x,':','Target','Color',selected_color,'LineWidth',1.5, ...
    'HandleVisibility','off');
scatter(target_x,C(shift_idx),95,selected_color,'filled', ...
    'MarkerEdgeColor','w','HandleVisibility','off'); hold off;
xlabel('Normalized translation r/a'); ylabel('Field correlation C_n');
title(sprintf('Encoded radial memory | target r/a = %.3f',target_x));
legend('Encoded eigenstate','Random input','Location','best');
ylim([0 1.05]); grid on; set(gca,'FontSize',13,'GridAlpha',0.15,'Box','off');
if numel(x_range)>1, xlim([min(x_range) max(x_range)]); end

%% 8. Optional figure export
if save_figures
    output_dir = fullfile(fileparts(mfilename('fullpath')),'figures');
    if ~exist(output_dir,'dir'), mkdir(output_dir); end
    figs = findall(groot,'Type','figure');
    for k = 1:numel(figs)
        filename = sprintf('%s_target_%dpx', ...
            strrep(lower(figs(k).Name),' ','_'),shift_val);
        exportgraphics(figs(k),fullfile(output_dir,[filename '.png']), ...
            'Resolution',180);
    end
end
