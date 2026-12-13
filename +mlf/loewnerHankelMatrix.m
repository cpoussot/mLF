function LL = loewnerHankelMatrix(lam,mu,H_c,H_r)

%%% Compute combinations
comb_lam    = mlf.combinations_dim(size(H_c));
comb_mu     = mlf.combinations_dim(size(H_r));
if mean(comb_lam(:,1)) == 1
    comb_lam = comb_lam(:,2);
    comb_mu  = comb_mu(:,2);
end
%%% Compute Loewner matrix
n   = numel(lam);
LL  = [];%zeros(size(comb_mu,1),size(comb_lam,1));
for co = 1:size(comb_lam,1)%size(LL,2)
    tmp_lam = num2cell(comb_lam(co,:));
    LLtmp   = [];
    for li = 1:size(comb_mu,1)%size(LL,1)
        tmp_mu  = num2cell(comb_mu(li,:));
        %num     = H_c{tmp_lam{:}}-H_r{tmp_mu{:}};
        num     = H_r{tmp_mu{:}}-H_c{tmp_lam{:}};
        den     = 1;
        for ii = 1:n
            %den = den * (lam{ii}(tmp_lam{ii}) - mu{ii}(tmp_mu{ii}));
            den = den * (mu{ii}(tmp_mu{ii}) - lam{ii}(tmp_lam{ii}));
        end
        %den, pause
        LLtmp   = [LLtmp; num/den];
    end
    LL  = [LL LLtmp];
end

% %%% Compute Loewner matrix
% n   = numel(lam);
% LL  = [];%zeros(size(comb_mu,1),size(comb_lam,1));
% for li = 1:size(comb_mu,1)%size(LL,1)
%     tmp_mu  = num2cell(comb_mu(li,:));
%     LLtmp   = [];
%     for co = 1:size(comb_lam,1)%size(LL,2)
%         tmp_lam = num2cell(comb_lam(co,:));
%         %num     = H_c{tmp_lam{:}}-H_r{tmp_mu{:}};
%         num     = H_r{tmp_mu{:}}-H_c{tmp_lam{:}};
%         den     = 1;
%         for ii = 1:n
%             %den = den * (lam{ii}(tmp_lam{ii}) - mu{ii}(tmp_mu{ii}));
%             den = den * (mu{ii}(tmp_mu{ii}) - lam{ii}(tmp_lam{ii}));
%         end
%         LLtmp   = [LLtmp num/den];
%     end
%     LL  = [LL; LLtmp];
% end
% 
