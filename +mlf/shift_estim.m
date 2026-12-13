function k0 = shift_estim(m_c,m_r)

n       = numel(size(m_c))-1;
FLAG    = true;
k0      = 0;
% All values along all configurations 
lhs = '';
for l = 1:n
    lhs = [lhs ':,'];
end
lhs = lhs(1:end-1);
%
while FLAG
    eval(['Mc = squeeze(m_c(' lhs ',k0+1));'])
    eval(['Mr = squeeze(m_r(' lhs ',k0+1));'])
    M   = [Mc(:); Mr(:)];
    if sum(abs(M)) == 0
        k0 = k0 + 1;
    else
        FLAG = false;
    end
end
