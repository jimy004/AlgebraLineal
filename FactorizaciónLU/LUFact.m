function[_L,_U]=LUFact(_A)
% factorizacion LU sin pivotaje de una matriz A
 n=length(_A(:,1));
 m=length(_A(1,:));
 if m != n
  printf("different number of rows and columns");
  return;
 endif
 _L=eye(n);
 _U=_A;
 for k=1:n-1
  for i=k+1:n
    _L(i,k)=_U(i,k)/_U(k,k);
    _U(i,k)=0;
    for j=k+1:n
      _U(i,j)=_U(i,j)-_L(i,k)*_U(k,j);
    endfor
  endfor
%_L
%_U
 endfor
endfunction
