# MAGI Scientific Paper Standard (Adaptación EGM para Física y Óptica Teórica)

Este estándar define los criterios objetivos contra los cuales el Consejo Goldfish MAGI (**MELCHIOR-1**, **BALTHASAR-2**, **CASPER-3**) audita cualquier manuscrito producido en `paper-orchestra`.

## 1. Contrato de Alcance (`paper_spec.yaml`)
- **Tesis central explícita:** el manuscrito responde directamente a `idea.central_thesis` sin mezclar subproyectos fuera de alcance.
- **Hipótesis falsables:** cada afirmación principal está formulada como ecuación, condición de frontera, cota o teorema verificable.
- **Restricciones de formato:** respeta `venue`, `language`, `constraints.max_pages`, `constraints.figure_policy` y `constraints.numeric_density`.

## 2. Integridad Formal y Numérica (Nivel 1 — Veto Absoluto)
- **Lean 4:** todo proyecto Lean declarado compila con código `0`, `0 sorry` y únicamente axiomas estándar del núcleo (`propext`, `Classical.choice`, `Quot.sound`).
- **`Physlib` / Dimensiones:** toda magnitud física central satisface homogeneidad dimensional (`IsDimensionallyCorrect` o sistema de tipos SI) y convenciones métricas explícitas.
- **Aritmética certificada y doble validación:** las cantidades numéricas críticas se validan con dos métodos independientes (p. ej. intervalos certificados Arb / `mpmath.iv` + solver ODE/simbólico) y cualquier cota exportada a Lean pasa `decide`.
- **Cero *drift*:** toda ecuación, signo, unidad, teorema y cifra citada en el `.tex` coincide exactamente con los archivos `.lean`, `.py` y `.json` verificados.

## 3. Claridad Física y Limitaciones Honestas
- **Régimen de validez explícito:** toda aproximación (paraxial, geométrica, perturbativa, campo débil, sin retroacción, etc.) se declara explícitamente con su condición cuantitativa de validez.
- **Condiciones de frontera e invariantes:** se especifican condiciones asintóticas y leyes de conservación relevantes (flujo, unitariedad, causalidad).
- **Límites y *no-go*:** se documentan honestamente los regímenes donde el mecanismo falla o pierde validez física; no se confunde factibilidad matemática del modelo con viabilidad experimental.

## 4. Calidad Editorial de Revista
- **Notación:** todo símbolo está definido en su primera aparición y no cambia de significado entre secciones.
- **Trazabilidad:** cero referencias rotas (`\ref`, `\eqref`, `\cite`), bibliografía coherente con el texto y separación nítida entre resultados analíticos formales y simulaciones numéricas.
- **Parsimonia:** las figuras y tablas existen únicamente para iluminar el argumento central, sin rellenar páginas ni ocultar el desarrollo matemático.
