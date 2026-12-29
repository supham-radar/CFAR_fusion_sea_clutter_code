function U = decision_vectors()
%DECISION_VECTORS  The 8 decision vectors, one per row; column n = decision of node n
U = dec2bin(0:7) - '0';
end
