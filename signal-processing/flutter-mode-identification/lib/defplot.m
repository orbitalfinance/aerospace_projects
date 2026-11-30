function defplot (nv, nh, pv, ph, old);

subplot (nv, nh, (pv-1)*nh + ph);

if nargin == 5, hold on;end;

