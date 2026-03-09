function [invA]=InvFactPM(L,U,P,Q)
  n=length(L);
  invA=[];
  for k=1:n
  Y=Forwardsubs(L,P*e(k,n));
  Z=Backwardsubs(U,Y);
  X=Q*Z;
  invA=[invA,X];
  endfor
  endfunction
