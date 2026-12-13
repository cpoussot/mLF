% H_k=CA^(k−1)B k=1,2,...

function h = markov_ss(H,Z,T,VERBOSE)

Ndigit = 32;

%%% Compute combinations
n   = numel(Z);
nt  = length(T);
dim = zeros(1,n);
for ii = 1:n
    dim(ii) = length(Z{ii});
end
%%% Compute combinations 
if numel(dim) == 1
    comb    = mlf.combinations_dim(dim);
    h       = zeros(dim,nt);
else
    comb    = mlf.combinations_dim(dim);
    h       = zeros([dim nt]);
end
%%% Build tensor
N   = size(comb,1);
for ii = 1:N
    % Show advances
    if VERBOSE 
        fprintf('Evaluation %0.1f %%\n',min(floor(100*ii/N),100))
    end
    % Impulse 
    tmp_comma   = regexprep(num2str(comb(ii,:),Ndigit), '\s*', ',');
    tmp         = num2cell(comb(ii,:));
    for jj = 1:n
        tmp_z(jj) = Z{jj}(tmp{jj});
    end
    tmp_z_comma = regexprep(num2str(tmp_z,Ndigit), '\s*', ',');
    %eval(['h(tmp{:},1:nt) = impulse(H(' tmp_z_comma '),T);']);
    eval(['h(' tmp_comma ',1:nt) = impulse(H(' tmp_z_comma '),T);']);
end
%%% Scale with sampling time
eval(['tmp = H(' tmp_z_comma ');']);
dt  = tmp.Ts;
h   = dt*h;
