function [Tblk,n_] = toeplitz_blk(p_c,m_c,H_c)

Ndigit  = 32;
Tblk    = [];
n_      = size(H_c{1},1)-1;
%%% Compute combinations
n   = length(p_c);
dim = zeros(1,n);
for ii = 1:n
    dim(ii) = length(p_c{ii});
end
%%% Compute combinations 
comb    = mlf.combinations_dim(dim);
%%% Build tensor
N   = size(comb,1);
for ii = 1:N
    % Toeplitz 
    tmp_comma   = regexprep(num2str(comb(ii,:),Ndigit), '\s*', ',');
    eval(['col = [squeeze(m_c(' tmp_comma ',1)) zeros(1,n_)];']);
    eval(['row =  squeeze(m_c(' tmp_comma ',1:1+n_));'])
    %
    tmp     = toeplitz(col.',row);
    Tblk    = blkdiag(Tblk,tmp);
    %Tblk    = blkdiag(tmp,Tblk);
end

