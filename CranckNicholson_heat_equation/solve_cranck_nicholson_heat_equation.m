function [x_grid, t_grid, U] = solve_crank_nicholson_heat_equation(L, T, I, J)
  ## Resuelve la ecuacion de calor en derivadas parciales usando la discretizacion
  ## del dominio y las diferencias finitas. Para cada punto (x_i, t_i) del
  ## dominio, se genera el elemento de la matriz U en la posicion i y j , que
  ## contiene el valor de U(x_i, t_j).
  ##
  ## Input:
  ##    - L: Longitud del intervalo de definicion de la variable espacial.
  ##    - T: Longitud del intervalo de definición de la variable temporal.
  ##    - I: Numero de particiones que se realizan sobre el intervalo [0, L].
  ##    - J: Numero de particiones que se realizan sobre el intervalo [0, T].
  ##
  ## Output:
  ##    - x_grid: Un vector, representando la particion efectuada en el eje X.
  ##    - t_grid: Un vector, representando la particion efectuada en el eje Y.
  ##    - U: Una matriz, representando los valores de la funcion discretizada.

  %%%%%%%%%%%%%%%%%% Parametros iniciales %%%%%%%%%%%%%%%%%%%%
  x_grid = linspace(0,L,I+1);
  t_grid = linspace(0,T,J+1);
  U = zeros(I+1, J+1);

  h = L/I;
  k = T/J;
  alpha = k/(h^2);
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


  %%%%%%%%%%% Inicializacion de la matriz del sistema %%%%%%%%
  B = zeros(I-1, I-1);

  for k=1:I-1
    % Diagonal principal
    B(k,k) =1+alpha;
  endfor
  for k=2:I-1
    % Subdiagonal superior
    B(k-1,k) =-alpha/2;
  endfor
  for k=1:I-2
    % Subdiagonal inferior
    B(k+1,k) =-alpha/2;
  endfor
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  %%%%%%%%%%%%%%%%% Condiciones de frontera %%%%%%%%%%%%%%%%%%
  for i = 1:I+1
    U(i, 1) = f(x_grid(i));
  endfor

  for j = 1:J+1
    U(1, j) = l(t_grid(j));
    U(I+1, j) = r(t_grid(j));
  endfor
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

  %%%%%% Resolucion iterativa del sistema de ecuaciones %%%%%%
  K1=l(t_grid(k));
  K2=l(t_grid(k-1));
  K3=r(t_grid(k));
  K4=r(t_grid(k-1));
  for k = 2:J+1
    independent_term = 2*U(2:I, k-1);
    independent_term(1) = independent_term(1)+alpha*(K1+K2)/2;
    independent_term(I-1) = independent_term(I-1)+alpha*(K3+K4)/2;

 [L1,U1,P1,Q1]=LUFactPM(B);
 c1=lower_triangular_solver(L1,P1*independent_term);
    U(2:I, k) =upper_triangular_solver(U1,c1);
  endfor
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

endfunction
