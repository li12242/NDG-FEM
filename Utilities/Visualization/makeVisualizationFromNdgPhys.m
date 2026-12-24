%> @brief Create the visualization objects of a physical solver according to the mesh dimension.
%> \ingroup Utilities

function [ visual ] = makeVisualizationFromNdgPhys( physMat )
    if ( physMat.meshUnion(1).type == enumMeshDim.One )
        [ visual ] = makeVisualizationFromNdgPhys1d( physMat );
    elseif ( physMat.meshUnion(1).type == enumMeshDim.Two )
        [ visual ] = makeVisualizationFromNdgPhys2d( physMat );
    else
        [ visual ] = makeVisualizationFromNdgPhys3d( physMat );
    end
end

function [ visual ] = makeVisualizationFromNdgPhys3d( physMat )
    % Visual3d is an unimplemented abstract placeholder; nothing uses the
    % visual object in the current time loop (drawResult calls are
    % commented out), so return an empty placeholder instead.
    visual = [];
end

function [ visual ] = makeVisualizationFromNdgPhys1d( physMat )
    visual = [];
    for m = 1 : physMat.Nmesh
        visual = [ visual, Visual2d( physMat.meshUnion(m) ) ];
    end
end

function [ visual ] = makeVisualizationFromNdgPhys2d( physMat )
    visual = [];
    for m = 1 : physMat.Nmesh
        visual = [ visual, Visual2d( physMat.meshUnion(m) ) ];
    end
end