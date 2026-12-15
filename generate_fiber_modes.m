function [LP_Norm, constants] = generate_fiber_modes(core_radius,lambda,n_Core,n_Cladding,gridSize,pixel_size,include_negative_l)
%GENERATE_FIBER_MODES Sample normalized scalar LP mode profiles of a step-index fiber.
% Lengths in micrometers, gridSize in pixels.
% LP_Norm: one flattened normalized complex field per row.
% constants: columns [u, l, w, beta, m], with signed angular order l.
% Optional pixel_size defaults to 1 um, preserving the original grid.
% Optional include_negative_l defaults to false (original single branch).
% Set it true to include the degenerate exp(-i*l*phi) partner for l>0.

if nargin<6 || isempty(pixel_size), pixel_size=1; end
if nargin<7 || isempty(include_negative_l), include_negative_l=false; end
validateattributes(gridSize,{'numeric'},{'scalar','integer','>=',2});
validateattributes(pixel_size,{'numeric'},{'scalar','positive','finite'});
N = gridSize;
Center = N/2;             % Original coordinate convention
maxPlotRad = N/2*pixel_size;
if core_radius>=maxPlotRad
    warning('The simulated disk does not extend beyond the fiber core. Increase gridSize or pixel_size.');
end
Points = ((1:N)-Center)*pixel_size;
[x,y] = meshgrid(Points,Points);
[angle,rad] = cart2pol(x,y);

[solution,~] = solve_lp_modes(core_radius,n_Core,n_Cladding,lambda);
% Explicit field order avoids reliance on struct2array field ordering.
constants = [[solution.u].',[solution.l].',[solution.w].', ...
    [solution.beta].',[solution.m].'];
if include_negative_l
    partners = constants(constants(:,2)>0,:);
    partners(:,2) = -partners(:,2);
    constants = [constants;partners];
end

inCore = rad<=core_radius & rad<=maxPlotRad;
inCladding = rad>core_radius & rad<=maxPlotRad;
LP_Norm = complex(zeros(size(constants,1),N^2));
for m = 1:size(constants,1)
    u = constants(m,1); l = constants(m,2); w = constants(m,3);
    order = abs(l);       % Radial profile does not depend on sign of l
    phase_term = exp(1i*l*angle);
    mode = complex(zeros(N,N));
    % Evaluate only in the relevant regions (avoid K_l(0) singularity).
    mode(inCore) = besselj(order,u*rad(inCore)/core_radius) ...
        /besselj(order,u).*phase_term(inCore);
    % Exponentially scaled K_l improves numerical stability.
    z = w*rad(inCladding)/core_radius;
    mode(inCladding) = besselk(order,z,1)/besselk(order,w,1) ...
        .*exp(w-z).*phase_term(inCladding);
    LP = mode(:);
    LP_Norm(m,:) = (LP/norm(LP)).'; % Unit discrete L2 norm, not peak scaling
end
end
