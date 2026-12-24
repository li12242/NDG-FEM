%> @brief Partially-wet region type enumeration for the SWE.
%>
%> Identifies sponge, wet, dry and partially-wet (flood/dam-break)
%> cells used by the well-balanced wet/dry treatment.
%>
%> \ingroup SWE
classdef enumSWERegion < int8
    %ENUMSWEREGION Partially-wet region identifiers of the SWE
    %   Detailed explanation goes here
    
    enumeration
        Sponge              (3) % sponge cell
        Wet                 (4) % well cell (SWE)
        Dry                 (5) % dry cell (SWE)
        PartialWet          (6)
        PartialWetFlood     (7)
        PartialWetDamBreak  (8)
    end
    
end

