%======================================================================
%> @brief Evaluate the exact solution on all mesh nodes.
%>
%> Returns the exact solution of the advection benchmark at the given
%> time on every interpolation node of the mesh union, so it can be
%> compared with the numerical solution, e.g.
%>
%>     fexact = adv.evaluateExactField(adv.ftime);
%>     pos = makeNdgPostProcessFromNdgPhys(adv);
%>     err2 = pos.evaluateNormErr2(adv.fphys, fexact);
%>
%> @param[in] obj The solver object
%> @param[in] time Physical time of the exact solution
%> @retval fexact Exact solution on the nodes of each mesh (cell array)
%> \ingroup Advection
%======================================================================
%> This function is part of the NDG-FEM software.
%> @author li12242, Tianjin University, li12242@tju.edu.cn
%======================================================================
function [ fexact ] = evaluateExactField( obj, time )
fexact = cell( obj.Nmesh, 1 );
for m = 1:obj.Nmesh
    mesh = obj.meshUnion(m);
    fexact{m} = obj.getExtFunc( mesh.x, mesh.y, time );
end
end% func
