# AlgebraLineal

Repositorio con dos proyectos de Algebra Lineal y Metodos Numericos implementados en GNU Octave/MATLAB.

## Estructura del proyecto

### 1. `FactorizaciónLU`
Implementa y compara metodos para calcular la inversa de una matriz de Vandermonde:
- Factorizacion LU con pivotaje maximal (`LUFactPM.m` + `InvFactPM.m`).
- Factorizacion LU sin pivotaje con refinamiento iterativo (`LUFact.m` + `InvRefinamiento.m`).

Script principal:
- `Main.m`: construye la matriz, calcula ambas inversas y muestra errores `E1` y `E2`.

Funciones auxiliares:
- `Forwardsubs.m`, `Backwardsubs.m`, `e.m`.

Documento incluido:
- `Memòria Projecte àlgebra.pdf`.

### 2. `CranckNicholson_heat_equation`
Resuelve la ecuacion del calor 1D usando el esquema de Crank-Nicolson y visualiza la solucion en malla espacio-tiempo.

Script principal:
- `Principal.m`: define parametros (`L`, `T`, `I`, `J`), ejecuta el solver y grafica resultados.

Funciones principales:
- `solve_cranck_nicholson_heat_equation.m`
- `plot_solution.m`
- Condiciones iniciales/frontera: `f.m`, `l.m`, `r.m`
- Solvers triangulares y LU: `lower_triangular_solver.m`, `upper_triangular_solver.m`, `LUFactPM.m`

## Requisitos
- GNU Octave 6+ (recomendado) o MATLAB compatible.

## Como ejecutar

### Factorizacion LU
```matlab
cd('FactorizaciónLU')
Main
```

### Ecuacion de calor (Crank-Nicolson)
```matlab
cd('CranckNicholson_heat_equation')
Principal
```

## Notas
- El codigo esta orientado a practicas academicas de metodos numericos.
- En algunos archivos aparece la grafia `Cranck`; corresponde al metodo Crank-Nicolson.
