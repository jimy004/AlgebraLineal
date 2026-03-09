function [invA]=InvRefinamiento(L,U)
  n=length(L);
  invA=[];
  r_m=zeros(n,1); #r_m=resto
  r_mp=zeros(n,1); # r_mp= resto predecesor

  for k=1:n
   Y_0=Forwardsubs(L,e(k,n));
   r_0=e(k,n)-(L*Y_0);
        for m=1:n # Refinamiento de la y.
           if (m==1) #caso inicial
              v_m=Forwardsubs(L,r_0);
              Y_m=Y_0 + v_m;
              r_mp=r_0;
              r_m=e(k,n)-(L*Y_m);
           else #caso general
              v_m=Forwardsubs(L,r_m);
              Y_m=Y_m+v_m;
              r_mp=r_m;
              r_m=e(k,n)-(L*Y_m);
           end
           if (norm(r_m)<norm(r_mp))#condición para salir.
             break;
           end
        endfor
   X_0=Backwardsubs(U,Y_m);
   r_0=Y_m-(U*X_0);
        for m=1:n # Refinamiento de la x.
           if (m==1) #caso inicial
              v_m=Backwardsubs(U,r_0);
              X_m=X_0 + v_m;
              r_mp=r_0;
              r_m=Y_m-(U*X_m);
           else #caso general
              v_m=Backwardsubs(U,r_m);
              X_m=X_m + v_m;
              r_mp=r_m;
              r_m=Y_m-(U*X_m);
           end
           if (norm(r_m)<norm(r_mp))#condición para salir.
             break;
           end
        endfor
   invA=[invA,X_m];
  endfor
endfunction
