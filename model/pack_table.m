function q = pack_table(Mh)
%PACK_TABLE  Compact form of a table of decision-vector probabilities [ng^3 x 8]; UNPACK_TABLE is the inverse.
%   q.q123 [ng x ng x ng]: P(alarm at the three nodes);  q.q12, q.q13, q.q23 [ng x ng]: P(alarm at both nodes);
%   q.p1, q.p2, q.p3 [ng x 1]: P(alarm at the node).  Index = position in p_grid.
ng = round(size(Mh, 1)^(1/3)); Mh = reshape(Mh, [ng ng ng 8]); q.q123 = Mh(:,:,:,8);
q.q12 = reshape(Mh(:,:,1,7) + Mh(:,:,1,8), ng, ng); q.q13 = reshape(Mh(:,1,:,6) + Mh(:,1,:,8), ng, ng);
q.q23 = reshape(Mh(1,:,:,4) + Mh(1,:,:,8), ng, ng); q.p1 = reshape(sum(Mh(:,1,1,5:8), 4), ng, 1);
q.p2 = reshape(sum(Mh(1,:,1,[3 4 7 8]), 4), ng, 1); q.p3 = reshape(sum(Mh(1,1,:,[2 4 6 8]), 4), ng, 1);
end
