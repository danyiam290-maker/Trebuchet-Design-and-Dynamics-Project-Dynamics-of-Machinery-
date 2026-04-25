function result = trebuchet_physics_calibrated(inputValue, mode)

    if nargin < 1 || isempty(inputValue)
        fprintf('\nTrebuchet model options:\n');
        fprintf('1 = predict distance from angle\n');
        fprintf('2 = recommend angle from distance\n');
        choice = input('Enter 1 or 2: ');

        if choice == 1
            mode = 'distance_from_angle';
            inputValue = input('Enter the release angle in degrees: ');
        elseif choice == 2
            mode = 'angle_from_distance';
            inputValue = input('Enter the target distance in meters: ');
        else
            error('Invalid option. Run the function again and enter 1 or 2.');
        end
    elseif nargin < 2 || isempty(mode)
        mode = 'distance_from_angle';
    end

    p.g     = 9.81;
    p.L1    = 0.3665;
    p.L2    = 0.1130;
    p.Ls    = 0.1900;
    p.ma    = 0.28;
    p.mc    = 4.54;
    p.mp    = 0.0065;
    p.hAxle = 0.56;

    totalL  = p.L1 + p.L2;
    p.ra    = (p.L1 - p.L2)/2;
    p.Iarm  = (1/12)*p.ma*totalL^2 + p.ma*p.ra^2;

    data.angle_deg = [75 75 90 100 120];
    data.range_m   = [3.6 4.3 4.8 5.0 6.2];

    fitAngles = [75 90 100 120];
    fitRanges = [mean([3.6 4.3]) 4.8 5.0 6.2];

    params.eta      = 0.283;
    params.alphaDeg = 15.0;
    params.kDrop    = 1.685;
    params.mEq      = 0.0150;

    predictedFit = localPredictRange(fitAngles, p, params);
    rmse = sqrt(mean((predictedFit - fitRanges).^2));

    switch lower(mode)
        case 'distance_from_angle'
            angleDeg = inputValue;
            if ~isnumeric(angleDeg) || any(angleDeg <= 0)
                error('Angle must be a positive number in degrees.');
            end

            predictedRange = localPredictRange(angleDeg, p, params);

            result.mode             = mode;
            result.inputAngle_deg   = angleDeg;
            result.predictedRange_m = predictedRange;

        case 'angle_from_distance'
            targetDistance = inputValue;
            if ~isnumeric(targetDistance) || targetDistance <= 0
                error('Target distance must be a positive number in meters.');
            end

            angleGrid = linspace(60, 130, 500);
            rangeGrid = localPredictRange(angleGrid, p, params);
            [~, idx] = min(abs(rangeGrid - targetDistance));

            result.mode                 = mode;
            result.targetDistance_m     = targetDistance;
            result.recommendedAngle_deg = angleGrid(idx);
            result.predictedRange_m     = rangeGrid(idx);
            result.predictionError_m    = rangeGrid(idx) - targetDistance;
            result.angleSweep_deg       = angleGrid;
            result.angleSweepRange_m    = rangeGrid;

        otherwise
            error('Mode must be ''distance_from_angle'' or ''angle_from_distance''.');
    end

    result.parameters     = params;
    result.geometry       = p;
    result.measuredData   = data;
    result.fitAngles_deg  = fitAngles;
    result.fitRanges_m    = fitRanges;
    result.fitPredicted_m = predictedFit;
    result.fitRMSE_m      = rmse;

    fprintf('\n===== TREBUCHET MODEL =====\n');
    fprintf('Projectile mass used      : %.4f kg\n', p.mp);
    fprintf('Counterweight mass used   : %.2f kg\n', p.mc);
    fprintf('Effective launch angle    : %.1f deg\n', params.alphaDeg);
    fprintf('Energy efficiency factor  : %.3f\n', params.eta);
    fprintf('Fit RMSE                  : %.3f m\n', rmse);

    if strcmpi(mode, 'distance_from_angle')
        fprintf('Input angle               : %.2f deg\n', angleDeg);
        fprintf('Predicted distance        : %.3f m\n', predictedRange);
    else
        fprintf('Target distance           : %.3f m\n', targetDistance);
        fprintf('Recommended angle         : %.2f deg\n', result.recommendedAngle_deg);
        fprintf('Predicted distance        : %.3f m\n', result.predictedRange_m);
    end
    fprintf('===========================\n\n');

    anglePlot = linspace(60, 130, 400);
    rangePlot = localPredictRange(anglePlot, p, params);

    figure('Name','Trebuchet Physics-Calibrated Model','NumberTitle','off');
    plot(anglePlot, rangePlot, 'b-', 'LineWidth', 1.8); hold on;
    plot(data.angle_deg, data.range_m, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
    plot(fitAngles, predictedFit, 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    grid on;
    xlabel('Angle setting (deg)');
    ylabel('Thrown distance (m)');
    title('Measured Trials vs Physics-Based Calibrated Model');
    legend('Model prediction', 'Measured trials', 'Model at fit points', 'Location', 'best');

end

function range = localPredictRange(angleDeg, p, params)
% I kept this part simple on purpose: energy in, speed out, then projectile motion.

    theta = deg2rad(angleDeg);
    hDrop = params.kDrop * p.L2 .* (1 - cos(theta));
    PE = p.mc * p.g .* hDrop;
    KEusable = params.eta .* PE;

    Ieq = p.Iarm + params.mEq * p.L1^2;
    omega = sqrt(max(0, 2 .* KEusable ./ Ieq));
    v = p.L1 .* omega;

    alpha = deg2rad(params.alphaDeg);
    x0 = p.L1 * cos(alpha);
    y0 = p.hAxle + p.L1 * sin(alpha);

    vx = v .* cos(alpha);
    vy = v .* sin(alpha);
    tFlight = (vy + sqrt(vy.^2 + 2*p.g*y0)) ./ p.g;

    range = x0 + vx .* tFlight;
end
