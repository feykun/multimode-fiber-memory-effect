function residual = fiber_characteristic_equation(a,nCore,nCladding,lambda,l,u)
%FIBER_CHARACTERISTIC_EQUATION Residual of the scalar step-index fiber characteristic equation.
% Zeroes of this function determine the guided LP modes. Vectorized in u.
% Only 0<u<V is physically meaningful. The ratio has poles; the mode
% finder brackets upward sign changes and checks the final residual.
k = 2*pi/lambda;
V = k*a*sqrt(nCore^2-nCladding^2);
w = sqrt(V^2-u.^2);
coreTerm = besselj(l,u)./(u.*besselj(l-1,u));
% Scaled modified Bessel functions: exponential factors cancel in ratio.
claddingTerm = besselk(l,w,1)./(w.*besselk(abs(l-1),w,1));
residual = coreTerm+claddingTerm;
end
