function [g,gf,info] = tf_lagrangian_td(p_c,c,T,n_)

%Ndigit  = 32;
info    = [];
wc      = T*c;

%%% Compute combinations
syms s
n = numel(p_c);
xlist{1} = 's';
for ii = 1:n
    dim(ii) = length(p_c{ii});
    eval(['x' num2str(ii) ' = sym(''x' num2str(ii) ''');']);
    eval(['xlist{ii+1} = x' num2str(ii) ';'])
end

S   = (s.^(0:n_)).';
% B   = S;
% for i = 1:n
%     eval(['Bi = (1./(x' num2str(i) '-p_c{i}));']);
%     B   = kron(Bi.',B);
% end
B   = 1;
for i = 1:n
    eval(['Bi = (1./(x' num2str(i) '-p_c{i}));']);
    B   = kron(B,Bi.');
end
B   = kron(B,S);
g   = sum(wc.*B)/sum(c.*B);
gf  = matlabFunction(g,'Vars',xlist);

%g               = sum(num)/sum(den);
info.basis      = B;

% info.num        = num.';
% info.den        = den.';
% info.num_coeff  = NUM.';
% info.den_coeff  = DEN.';
% info.c          = c;
% info.w          = w;
