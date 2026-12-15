function [Q, T2, C, result] = encode_radial_memory(T, MM, rt, rt_range, plot_corr, opts)
%ENCODE_RADIAL_MEMORY Encode a radial translation in a transmission matrix.
% Sarp Feykun Sener, ECOS Lab, Bilkent University, UNAM (2023).
% Based on H. Yilmaz et al., Customizing the Angular Memory Effect for
% Scattering Media.
%
% [Q,T2,C,result] = encode_radial_memory(T,MM,rt,rt_range,plot_corr,opts)
%
% T: N-by-N spatial transmission matrix.
% MM: N-by-m modal field matrix (use eye(N) for a real-space calculation).
% rt: actual target translation in integer pixels; must occur in rt_range.
% rt_range: vector of integer shifts, e.g. 0:10 or [-2 0 2 5].
% plot_corr: true to plot the correlation curves (default true).
% opts.eigen_index: chosen eigenvector, sorted by ascending eigenvalue;
%                   [] selects largest eigenvalue (default).
% opts.phase: phase in the Hermitian operator (default zero).
% opts.return_full_T2: store full shifted matrices (default true if >=2
%     outputs are requested). Otherwise T2=[].
%
% Q: Hermitian memory operator. T2: full translated matrices, if requested.
% C: normalized field correlation for selected eigenstate, regardless of
%    plotting. result: projected matrices, eigenvectors and random baseline.
% NOTE: the old rt argument was a MATLAB index; it is now a displacement.

if nargin < 5 || isempty(plot_corr), plot_corr = true; end
if nargin < 6 || isempty(opts), opts = struct(); end
if ~isfield(opts,'eigen_index'), opts.eigen_index = []; end
if ~isfield(opts,'phase'), opts.phase = 0; end
if ~isfield(opts,'return_full_T2')
    opts.return_full_T2 = nargout>=2;
end
validateattributes(MM,{'numeric'},{'2d','nonempty','finite'});
[N,m] = size(MM);
side = sqrt(N);
assert(side==floor(side),'Number of spatial pixels must be a perfect square.');
validateattributes(rt_range,{'numeric'},{'vector','integer','nonempty','finite','real'});
validateattributes(rt,{'numeric'},{'scalar','integer','finite','real'});
validateattributes(opts.phase,{'numeric'},{'scalar','finite','real'});
rt_range = rt_range(:).';
assert(numel(unique(rt_range))==numel(rt_range),'Shifts must be unique.');
target_idx = find(rt_range==rt,1);
assert(~isempty(target_idx),'Target rt must be in rt_range.');

%% 1. Unshifted transmission matrix in the modal basis
assert(isnumeric(T) && isequal(size(T),[N N]),'T must be N-by-N.');
T1M = MM'*T*MM;

%% 2. Shift input and output
% A circular shift of the rows and columns of T is equivalent to P*T*P'.
% Use pixel indices to perform both shifts without constructing P.
% Project each shifted matrix before proceeding to the next displacement.
nShift = numel(rt_range);
T2M = complex(zeros(m,m,nShift));
T2 = [];
if opts.return_full_T2 && nargout>=2
    T2 = complex(zeros(N,N,nShift));
end
pixel_indices = reshape(1:N,side,side);
for j = 1:nShift
    p = circshift(pixel_indices,[rt_range(j),0]);
    p = p(:);
    shifted_T = T(p,p);
    T2M(:,:,j) = MM'*shifted_T*MM;
    if ~isempty(T2), T2(:,:,j) = shifted_T; end
end

%% 3. Memory operator and eigenstates
% SVD-based pseudoinverse is more stable than inv(T1M'*T1M)*T1M'.
Q0 = pinv(T1M)*T2M(:,:,target_idx);
Qphase = exp(1i*opts.phase)*Q0;
Q = (Qphase+Qphase')/2;
[V,L] = eig(Q);
[eigenvalues,order] = sort(real(diag(L)),'ascend');
V = V(:,order);
if isempty(opts.eigen_index)
    v = m;
else
    v = opts.eigen_index;
    validateattributes(v,{'numeric'},{'scalar','integer','>=',1,'<=',m});
end

%% 4. Correlation with the unshifted output
% Same coefficient-space overlap as the original publication script.
% If sampled modes are not orthonormal, this differs from the full
% spatial-field overlap. Preserve this convention for reproducibility.
R = randn(m,1)+1i*randn(m,1);
R = R/norm(R);
U1 = T1M*V(:,v);
U1R = T1M*R;
C = zeros(1,nShift); C_R = zeros(1,nShift);
u2real = complex(zeros(N,nShift));
u2Rreal = complex(zeros(N,nShift));
for j = 1:nShift
    U2 = T2M(:,:,j)*V(:,v);
    U2R = T2M(:,:,j)*R;
    C(j) = field_overlap(U1,U2);
    C_R(j) = field_overlap(U1R,U2R);
    u2real(:,j) = MM*U2;
    u2Rreal(:,j) = MM*U2R;
end
result = struct('T1M',T1M,'T2M',T2M,'Q0',Q0,'V',V, ...
    'eigenvalues',eigenvalues,'eigen_index',v,'target_index',target_idx, ...
    'C_R',C_R,'random_input',R,'u2real',u2real,'u2Rreal',u2Rreal, ...
    'rt_range',rt_range);

%% 5. Optional correlation figure
if plot_corr
    figure('Name','Encoded memory effect','Color','w');
    plot(rt_range,C,'-o','Color',[0.06 0.42 0.62],'LineWidth',2, ...
        'MarkerFaceColor',[0.06 0.42 0.62]); hold on;
    plot(rt_range,C_R,'--s','Color',[0.40 0.43 0.47],'LineWidth',1.6, ...
        'MarkerFaceColor','w');
    xline(rt,':','Encoded shift','HandleVisibility','off'); hold off;
    xlabel('Translation (pixels)'); ylabel('Field correlation C_n');
    legend('Eigenvector input','Random input','Location','best');
    ylim([0 1.02]); grid on; set(gca,'FontSize',13);
end
end

function c = field_overlap(a,b)
% Normalized magnitude of the complex field overlap.
den = norm(a)*norm(b);
if den==0
    c = NaN; % Correlation is undefined for a zero field.
else
    c = min(1,abs(a'*b)/den);
end
end
