%Declaración de variables.
c = [1; 2; 3; 4; 5; 0.1; 0.2; 0.3; 0.4; 0.5]; %vector proporcionado por el enunciado.
A = vander(c); % Matriz de Vandermonde.
%--------------------------------------------------------------------------------------------------
% Método I: Factorización LU con pivotaje maximal.

[L1,U1,P1,Q1]=LUFactPM(A);
[invA1]=InvFactPM(L1,U1,P1,Q1);

% Metodo II: Refinamiento.

[L2,U2]=LUFact(A);
[invA2]=InvRefinamiento(L2,U2);

%--------------------------------------------------------------------------------------------------
%Problemas propuestos.
%a)
disp("Inversa de A con factorización LU con pivotaje maximal:\n");
disp(invA1);
disp("\nInversa de A con refinamiento:\n");
disp(invA2);
%b)
n=length(A);
E1=[];
for k=1:n
  a_k=A*e(k,n);
  E1_k=norm(invA1*a_k-e(k,n));
  E1=[E1,E1_k];
endfor
disp("\nLa norma de E1:\n");
disp(norm(E1));
%c)
E2=[];
for k=1:n
  a_k=A*e(k,n);
  E2_k=norm(invA2*a_k-e(k,n));
  E2=[E2,E2_k];
endfor
disp("\nLa norma de E2:\n");
disp(norm(E2));
%d)
disp("\n d)Proporciona los valores de E1 y E2");
E1
E2

