function H = hankel(y,k,M,L)

k   = k+1;
H   = hankel(y(k:k+M-1),y(k+M-1:k+M+L-2));
