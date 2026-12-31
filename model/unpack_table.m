function Mh = unpack_table(q)
%UNPACK_TABLE  Probabilities of the 8 decision vectors [ng^3 x 8] from the compact form of PACK_TABLE.
%   Rows: threshold triples, index of node 1 varying fastest. Columns: order of DECISION_VECTORS.
ng = numel(q.p1); [I1, I2, I3] = ndgrid(1:ng, 1:ng, 1:ng); I1 = I1(:); I2 = I2(:); I3 = I3(:);
t = q.q123(:); p1 = q.p1(I1); p2 = q.p2(I2); p3 = q.p3(I3);
a = q.q12(I1 + ng*(I2-1)); b = q.q13(I1 + ng*(I3-1)); c = q.q23(I2 + ng*(I3-1));
Mh = max([1-p1-p2-p3+a+b+c-t, p3-b-c+t, p2-a-c+t, c-t, p1-a-b+t, b-t, a-t, t], 0);      % inclusion-exclusion
end
