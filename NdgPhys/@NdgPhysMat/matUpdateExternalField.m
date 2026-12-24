%> @brief Update the external field for the boundary conditions.
%> @details
%> The default implementation is a no-op. The subclasses that use an
%> external field on the boundary (e.g. the advection solvers with
%> the Clamped boundary condition) override it to evaluate the
%> external field on the boundary nodes before every RK stage.
%> \ingroup NdgPhys
function matUpdateExternalField( obj, time, fphys )
end% func
