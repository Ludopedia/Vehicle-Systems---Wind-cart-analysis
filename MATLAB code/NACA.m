function [CL, CD] = NACA(alpha)
% GETAEROCOEFFS Returns Lift (CL) and Drag (CD) coefficients for a given
% angle of attack (alpha in degrees, range [1, 90]) digitized from the reference plot.
%
% Usage:
%   [CL, CD] = getAeroCoeffs(15);       % Returns CL and CD at 15 deg
%   [CL, CD] = getAeroCoeffs([0:5:90]); % Vectorized input
%   getAeroCoeffs();                    % Plots the recreated graph

    % High-density digitized anchor points (Angle of Attack in degrees)
    alpha_data = [ ...
        1.0,  2.0,  3.0,  4.0,  5.0,  6.0,  7.0,  8.0,  9.0, 10.0, ...
       11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0, ...
       21.0, 22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, ...
       32.0, 34.0, 36.0, 38.0, 40.0, 42.0, 44.0, 46.0, 48.0, 50.0, ...
       52.0, 54.0, 56.0, 58.0, 60.0, 62.0, 64.0, 66.0, 68.0, 70.0, ...
       72.0, 74.0, 76.0, 78.0, 80.0, 82.0, 84.0, 86.0, 88.0, 90.0];

    % Digitized Lift Coefficient (CL) values
    CL_data = [ ...
       0.145, 0.285, 0.425, 0.560, 0.690, 0.815, 0.935, 1.045, 1.145, 1.230, ...
       1.288, 1.320, 1.330, 1.280, 1.150, 0.980, 0.810, 0.680, 0.655, 0.675, ...
       0.715, 0.755, 0.778, 0.785, 0.780, 0.768, 0.748, 0.720, 0.685, 0.645, ...
       0.565, 0.490, 0.435, 0.402, 0.386, 0.382, 0.384, 0.387, 0.386, 0.382, ...
       0.373, 0.362, 0.348, 0.331, 0.313, 0.294, 0.275, 0.255, 0.234, 0.212, ...
       0.190, 0.168, 0.146, 0.125, 0.104, 0.083, 0.062, 0.041, 0.020, 0.000];

    % Digitized Drag Coefficient (CD) values
    CD_data = [ ...
       0.008, 0.010, 0.012, 0.014, 0.016, 0.019, 0.022, 0.026, 0.031, 0.038, ...
       0.046, 0.056, 0.068, 0.105, 0.148, 0.188, 0.216, 0.234, 0.250, 0.278, ...
       0.345, 0.425, 0.495, 0.548, 0.588, 0.620, 0.644, 0.660, 0.668, 0.672, ...
       0.670, 0.662, 0.656, 0.658, 0.668, 0.684, 0.702, 0.722, 0.740, 0.756, ...
       0.770, 0.784, 0.798, 0.812, 0.826, 0.840, 0.855, 0.872, 0.892, 0.914, ...
       0.938, 0.962, 0.986, 1.010, 1.035, 1.060, 1.086, 1.112, 1.138, 1.165];

    % If no input argument is provided, plot the curves
    if nargin == 0
        alpha_fine = linspace(1, 90, 1000);
        CL_fine = interp1(alpha_data, CL_data, alpha_fine, 'pchip');
        CD_fine = interp1(alpha_data, CD_data, alpha_fine, 'pchip');

        figure('Color', 'w', 'Position', [100, 100, 720, 560]);
        plot(alpha_fine, CL_fine, 'k-', 'LineWidth', 1.4); hold on;
        plot(alpha_fine, CD_fine, 'k--', 'LineWidth', 1.4);
        
        xlim([0 90]);
        ylim([0 1.5]);
        xticks(0:10:90);
        yticks(0:0.5:1.5);
        
        xlabel('Attack angle (deg)', 'FontSize', 12);
        ylabel('C_L and C_D', 'FontSize', 12);
        legend({'C_L', 'C_D'}, 'Location', 'northeast', 'FontSize', 11);
        
        set(gca, 'Box', 'on', 'TickDir', 'in', 'FontSize', 11, 'LineWidth', 0.8);
        hold off;
        return;
    end

    % Validate input range
    if any(alpha < pi/180) || any(alpha > pi/2)
        warning('Input alpha is outside the digitized curve range [1, 90] deg. Extrapolating linearly.');
    end

    % Shape-preserving piecewise cubic interpolation (prevents overshoot at sharp stall)
    alphadeg = alpha*180/3.14;
    CL = interp1(alpha_data, CL_data, alphadeg, 'pchip', 'extrap');
    CD = interp1(alpha_data, CD_data, alphadeg, 'pchip', 'extrap');
end