%> @brief Initialize the soler with the options, fphysical field and solver methods.
%> \ingroup NdgPhys
function initPhysFromOptions( obj, mesh )
    % call the superclass methods
    initPhysFromOptions@NdgPhys( obj, mesh );
    
    % set the physical field for the NdgPhysMat solver
    for m = 1:obj.Nmesh
        Np = obj.meshUnion(m).cell.Np;
        K = obj.meshUnion(m).K;
        obj.frhs{m} = zeros( Np, K, obj.Nvar );
        if ~isempty( mesh(m).BoundaryEdge )
            %> 2d/3d: the external field lives on the boundary edge
            %> nodes in the boundary-edge order
            Nfp = mesh(m).BoundaryEdge.Nfp;
            Ne = mesh(m).BoundaryEdge.Ne;
            obj.fext{m} = zeros( Nfp, Ne, obj.Nfield );
        elseif ( mesh(m).type == enumMeshDim.One )
            %> 1d: the external field is stored on the whole mesh
            %> nodes, indexed by the legacy face-node API (eidM/eidP)
            Np = mesh(m).cell.Np;
            obj.fext{m} = zeros( Np, mesh(m).K, obj.Nfield );
        end
    end

    % The output file is created lazily at the start of the
    % temporal integration (see matEvaluateTemporalDiscrete), so that
    % merely building the benchmark does not clobber a previous
    % output of the same case name.

    % initilize the solver methods
    [ obj.advectionSolver, obj.viscositySolver ] = initSolver( obj );

    %> set the final time
    obj.ftime = obj.getOption('finalTime');
    if obj.option.isKey('CFL')
        obj.cfl = obj.getOption('CFL');
    elseif obj.option.isKey('cfl')
        obj.cfl = obj.getOption('cfl');
    elseif obj.option.isKey('Cfl')
        obj.cfl = obj.getOption('Cfl');
    else
        obj.cfl = 1;
    end
    %> choose the limiter
    [ obj.limiter ] = initSlopeLimiter( obj );
end% func