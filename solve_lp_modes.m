function [solution,totalNumModes] = solve_lp_modes(coreRadius,nCore,nCladding,wavelength)
%SOLVE_LP_MODES Find scalar LP solutions of the step-index characteristic equation.
% The search preserves the original 10,000-point scan and upper margin
% V-0.1 for publication compatibility (where V>0.1). Consequently very
% near-cutoff modes may be omitted. One solution per nonnegative l is
% returned; generate_fiber_modes can append its negative-l degenerate partner.

validateattributes(coreRadius,{'numeric'},{'scalar','positive','finite'});
validateattributes(wavelength,{'numeric'},{'scalar','positive','finite'});
assert(isscalar(nCore)&&isscalar(nCladding)&&isfinite(nCore)&& ...
    isfinite(nCladding)&&nCore>nCladding&&nCladding>0, ...
    'Require nCore > nCladding > 0.');
v = (2*pi*coreRadius/wavelength)*sqrt(nCore^2-nCladding^2);
k = 2*pi/wavelength;
solution = struct('u',{},'l',{},'w',{},'beta',{},'m',{});

fineNPoints = 10000;
upper = v-0.1; % Original cutoff margin
if v<=0.1, upper = v*(1-1e-6); end
fineURange = linspace(max(realmin,v*1e-8),upper,fineNPoints);

for iL = 0:ceil(v)
    % Vectorized version of the original upward sign-change search.
    % Downward crossings usually correspond to poles of the ratio form.
    residual = fiber_characteristic_equation(coreRadius,nCore,nCladding,wavelength,iL,fineURange);
    left = residual(1:end-1); right = residual(2:end);
    coarseSolutions = find(isfinite(left)&isfinite(right)& ...
        left<0 & right>=0);
    radialOrder = 0;
    for idx = coarseSolutions(:).'
        bracket = fineURange([idx idx+1]);
        fun = @(u)fiber_characteristic_equation(coreRadius,nCore,nCladding,wavelength,iL,u);
        [u,err,flag] = fzero(fun,bracket);
        % Reject singularities mistakenly bracketed as roots.
        if flag<=0 || ~isfinite(err) || abs(err)>1e-6, continue; end
        radialOrder = radialOrder+1;
        solution(end+1) = struct('u',u,'l',iL, ...
            'w',sqrt(v^2-u^2),'beta',sqrt(k^2*nCore^2-(u/coreRadius)^2), ...
            'm',radialOrder); %#ok<AGROW>
    end
    if isempty(coarseSolutions), break; end % Preserve original stopping rule
end
assert(~isempty(solution),'No guided modes found with the current search grid.');
% Angular degeneracy, not radial order: l=0 once, l>0 twice.
totalNumModes = numel(solution)+sum([solution.l]>0);
end
