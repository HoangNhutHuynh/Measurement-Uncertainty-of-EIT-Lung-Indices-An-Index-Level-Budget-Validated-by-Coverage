function C = sim_compliance(an, peep, E)
%SIM_COMPLIANCE  Pixel/element compliance curves of the decremental PEEP model.
%   C = sim_compliance(an, peep, E)
%   an   : anatomy struct (sim_anatomy / sim_element_anatomy), uses an.v, an.w
%   peep : 1 x K PEEP values
%   E    : cfg.e2 (pbest_ventral, pbest_dorsal, width)
%   Gaussian curve in PEEP around a best PEEP that rises from ventral to
%   dorsal; amplitude = regional ventilation weight w. Used by E2 and E8.
%
%   Author: Hoang Nhut Huynh

Pb = E.pbest_ventral + (E.pbest_dorsal - E.pbest_ventral) * an.v;
C  = an.w .* exp(-((peep - Pb) / E.width).^2);           % nPoints x K
end
