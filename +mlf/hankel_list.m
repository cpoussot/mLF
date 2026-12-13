function H = hankel_list(h,k,VERBOSE)

Ndigit  = 32;
% All values along all configurations
n   = numel(size(h))-1;
lhs = '';
for l = 1:n
    lhs = [lhs ':,'];
end
lhs = lhs(1:end-1);
% Remove the k0 terms equal 0
eval(['h = h(' lhs ',k+1:end);']);
%
size_m  = size(h);
nt      = size_m(end); % numb of time-domain points
nt2     = floor(nt/2);
%%% Compute combinations 
if numel(size_m(1:end-1)) == 1
    dim     = [size_m(1:end-1) 1];
    comb    = mlf.combinations_dim(dim);
    comb    = comb(:,1);
else
    dim     = size_m(1:end-1);
    comb    = mlf.combinations_dim(dim);
end
%%% Build Hankel matrices tensor
N   = size(comb,1);
H   = cell(dim);
for ii = 1:N
    % Show advances
    if VERBOSE 
        fprintf('Evaluation %0.1f %%\n',min(floor(100*ii/N),100))
    end
    % Hankel
    tmp_comma   = regexprep(num2str(comb(ii,:),Ndigit), '\s*', ',');
    eval(['H{' tmp_comma '} = mlf.hankel(h(' tmp_comma ',1:nt),0,nt2,nt2);'])
end
