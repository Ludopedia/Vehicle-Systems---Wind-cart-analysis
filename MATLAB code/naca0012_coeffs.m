function [CL, CD] = naca0012_coeffs(alpha_s)
% NACA0012_COEFFS  Lift and drag coefficients for NACA0012 foil.
%
%   [CL, CD] = naca0012_coeffs(alpha_s)
%
%   Inputs
%   ------
%   alpha_s : angle of attack [rad], scalar.
%             As defined in Reina & Foglia (2019), Eq. (7).
%
%   Outputs
%   -------
%   CL : lift coefficient [-].
%        Odd symmetry:  CL(-a) = -CL(a).
%   CD : drag coefficient [-].
%        Even symmetry: CD(-a) =  CD(a).
%
%   Status: SKELETON — to be implemented from Reina & Foglia Fig. 3.
%   TODO:
%     - digitize CL(alpha), CD(alpha) from Fig. 3
%     - interpolate (pchip) in alpha
%     - apply symmetry in alpha
%     - clamp outside [0, pi/2]

    % --- TODO: replace with real implementation ---
    CL = zeros(size(alpha_s));
    CD = zeros(size(alpha_s));

end