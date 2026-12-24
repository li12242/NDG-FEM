function [ limiterSolver ] = initLimiter( obj )
%INITLIMITER Build the limiter solver from the options
%   Detailed explanation goes here

if obj.option.isKey('SWELimiterType')
    if obj.getOption('SWELimiterType') == enumSWELimiter.OnDepth
        limiterSolver = SWEDepthLimiter2d();
    elseif obj.getOption('SWELimiterType') == enumSWELimiter.OnElevation
        limiterSolver = SWEElevationLimiter2d();
    end
else
    limiterSolver = SWEDepthLimiter2d();
end
end

