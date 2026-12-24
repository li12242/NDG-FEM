%> @brief Build the Coriolis source-term solver from the options.
%>
%> Returns the none, beta-plane approximation or latitude-file
%> based Coriolis solver selected by the CoriolisType option
%> (default: none).
%>
%> \ingroup SWE
function [ coriolisSolver ] = initCoriolisSolver( obj )
%INITCORIOLISSOLVER Build the Coriolis solver from the options
%   Detailed explanation goes here

if obj.option.isKey('CoriolisType') % the option exist
    switch obj.getOption('CoriolisType')
        case enumSWECoriolis.None
            coriolisSolver = NonCoriolisTermSolver();
        case enumSWECoriolis.Beta
            m = obj.getOption('CoriolisParameter_f0');
            n = obj.getOption('CoriolisParameter_beta');
            coriolisSolver = BetaApproCoriolisTermSolver(m, n);
        case enumSWECoriolis.Latitude
            file = obj.getOption('LatitudeFilePath');
            coriolisSolver = LatitudeCoriolisTermSolver(obj, file);
    end
else % the option does not exist
    coriolisSolver = NonCoriolisTermSolver();
end

end

