%> @brief Create the advection and diffusion solvers from the options.
%> 
%> Selects the advection solver for the mesh dimension according to
%> the "integralType" (quadrature-free or Gauss quadrature) and
%> "equationType" (strong or weak) options, and returns the null
%> viscosity solver as the diffusion solver.
%> \ingroup NdgPhys
function [ adv, vis ] = initSolver( physMat )
%INITSOLVER Create the advection and diffusion solvers from the options
%   Detailed explanation goes here

integralType = physMat.getOption('integralType');
equType = physMat.getOption('equationType');
dim = physMat.meshUnion(1).type;

if ( dim == enumMeshDim.One )
    adv = initAdvSolver1d( physMat, integralType, equType );
elseif ( dim == enumMeshDim.Two )
    adv = initAdvSolver2d( physMat, integralType, equType );
elseif ( dim == enumMeshDim.Three )
    adv = initAdvSolver3d( physMat, integralType, equType );
end

vis = NdgNonVisSolver( physMat );
end

function [ adv ] = initAdvSolver3d( physMat, integralType, equType )

if (integralType == enumDiscreteIntegral.QuadratureFree)
    if( equType == enumDiscreteEquation.Strong )
        adv = NdgQuadFreeStrongFormAdvSolver3d( physMat );
    elseif( equType == enumDiscreteEquation.Weak )
        error( 'NdgPhysMat:initSolver', ...
            'The 3d quadrature-free weak-form advection solver is not implemented yet; use the strong form.' );
    end
elseif (integralType == enumDiscreteIntegral.GaussQuadrature)
    if( equType == enumDiscreteEquation.Strong )
        adv = NdgGaussQuadStrongFormAdvSolver3d( physMat );
    elseif( equType == enumDiscreteEquation.Weak )
        error( 'NdgPhysMat:initSolver', ...
            'The 3d Gauss-quadrature weak-form advection solver is not implemented yet; use the strong form.' );
    end
end

end

function [ adv ] = initAdvSolver1d( physMat, integralType, equType )

if (integralType == enumDiscreteIntegral.QuadratureFree)
    if( equType == enumDiscreteEquation.Strong )
        adv = NdgQuadFreeStrongFormAdvSolver1d( physMat );
    elseif( equType == enumDiscreteEquation.Weak )
        adv = NdgQuadFreeWeakFormAdvSolver1d( physMat );
    end
elseif (integralType == enumDiscreteIntegral.GaussQuadrature)
    if( equType == enumDiscreteEquation.Strong )
        adv = NdgGaussQuadStrongFormAdvSolver1d( physMat );
    elseif( equType == enumDiscreteEquation.Weak )
        adv = NdgGaussQuadWeakFormAdvSolver1d( physMat );
    end
end

end

function [ adv ] = initAdvSolver2d( physMat, integralType, equType )

if (integralType == enumDiscreteIntegral.QuadratureFree)
    if( equType == enumDiscreteEquation.Strong )
        adv = NdgQuadFreeStrongFormAdvSolver2d( physMat );
    elseif( equType == enumDiscreteEquation.Weak )
        adv = NdgQuadFreeWeakFormAdvSolver2d( physMat );
    end
elseif (integralType == enumDiscreteIntegral.GaussQuadrature)
    if( equType == enumDiscreteEquation.Strong )
        adv = NdgGaussQuadStrongFormAdvSolver2d( physMat );
    elseif( equType == enumDiscreteEquation.Weak )
        adv = NdgGaussQuadWeakFormAdvSolver2d( physMat );
    end
end

end


