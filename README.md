# Procesos Físicos en Astrofísica

Material de estudio de la asignatura **Procesos Físicos en Astrofísica**, organizado por evaluación (Prueba 1, 2 y 3). Incluye clases, guías de problemas con soluciones, exámenes de práctica y resúmenes por capítulo del libro de referencia. Los resúmenes tienen síntesis, formulario, ejercicios resueltos y gráficos.

La primera parte del curso trata atmósferas estelares y transferencia radiativa. La segunda trata los procesos de radiación de alta energía (Rybicki & Lightman, capítulos 2 a 7).

## Estructura del repositorio

```
Astrophysical-Process/
├── Bibliografía/                 Libros de referencia (PDF)
├── Prueba 1/                     Atmósferas estelares y transferencia radiativa
│   ├── conts1.txt                Contenidos evaluados
│   ├── Lessons/                  Clases L1–L11
│   ├── Tareas/                   Problem Sheets 1–4 y Tareas 1–4, con soluciones
│   ├── Practice Exam/            Examen de práctica, soluciones (EN/ES) y hoja de fórmulas
│   ├── Resumen_Materia.pdf       Resumen de las clases 1–9
│   ├── Formulario.pdf
│   ├── Ejercicios_Soluciones.pdf
│   └── Resumenes/
│       ├── Tema1_CampoRadiacion_Transferencia.pdf
│       ├── Tema2_AtmosferaGris_Limbo.pdf
│       ├── Tema3_Opacidad.pdf
│       ├── Tema4_Atomo_Transiciones_Saha.pdf
│       ├── Tema5_Lineas_Clasificacion.pdf
│       └── src/                  Fuentes LaTeX + script de figuras
├── Prueba 2/                     R&L Caps. 2–4: campos, cargas en movimiento, relatividad
│   ├── conts2.txt
│   └── Resumenes/
│       ├── Cap2_TeoriaCamposRadiacion.pdf
│       ├── Cap3_RadiacionCargasMovimiento.pdf
│       ├── Cap4_CovarianciaRelativista.pdf
│       └── src/                  Fuentes LaTeX + script de figuras
└── Prueba 3/                     R&L Caps. 5–7: bremsstrahlung, sincrotrón, Compton
    ├── conts3.txt
    └── Resumenes/
        ├── Cap5_Bremsstrahlung.pdf
        ├── Cap6_Sincrotron.pdf
        ├── Cap7_Compton.pdf
        └── src/
```

## Bibliografía

| Archivo | Uso |
|---|---|
| `RadProc-RybLightman.pdf` | G. B. Rybicki & A. P. Lightman, *Radiative Processes in Astrophysics* (Wiley, 1979). Texto base de las Pruebas 2 y 3. |
| `Introduction to Stellar Astrophysics - Volume 2.pdf` | E. Böhm-Vitense, *Introduction to Stellar Astrophysics, Vol. 2: Stellar Atmospheres*. Apoyo para la Prueba 1. |

## Contenidos por evaluación

### Prueba 1: Atmósferas estelares

Transferencia radiativa, función fuente, atmósfera gris, aproximación de Eddington–Barbier, oscurecimiento al borde, opacidad, átomo de hidrógeno, transiciones radiativas, excitación e ionización (ecuación de Saha), ensanchamiento de líneas y clasificación espectral.

Material:
- Clases `L1`–`L11`, la mayoría en español.
- Cuatro guías de problemas y cuatro tareas, con soluciones.
- Examen de práctica resuelto, en inglés y en español.
- Resumen, formulario y ejercicios resueltos.
- Resúmenes por tema en `Resumenes/`. Siguen las clases, no los capítulos del libro, porque sólo las Clases 1–3 coinciden con el capítulo 1 de Rybicki & Lightman:

| PDF | Clases | Temas |
|---|---|---|
| `Tema1_CampoRadiacion_Transferencia.pdf` | 1–3 | Planck, Stefan–Boltzmann, Wien, $T_{\rm ef}$; intensidad específica y momentos, presión de radiación, límite de Eddington; ecuación de transferencia, solución formal, ETL y Kirchhoff, líneas de absorción y emisión |
| `Tema2_AtmosferaGris_Limbo.pdf` | 4–5 | Equilibrio radiativo, aproximación gris y de Eddington, $T(\tau)$, presión y $\log g$; Eddington–Barbier, oscurecimiento al limbo, tránsitos |
| `Tema3_Opacidad.pdf` | 6 | Fuentes de opacidad, H⁻, Thomson, Kramers, media de Rosseland, mecanismo κ |
| `Tema4_Atomo_Transiciones_Saha.pdf` | 7–9 | Átomo de hidrógeno, series, Inglis–Teller; coeficientes de Einstein, fuerza de oscilador, líneas prohibidas; Boltzmann, Saha, secuencia espectral |
| `Tema5_Lineas_Clasificacion.pdf` | 10–11 | Anchura equivalente, perfiles natural, colisional, Doppler y Voigt, Zeeman, rotación; curva de crecimiento, $\log g$, $T_{\rm ef}$, [Fe/H] y $v\sin i$ |

Cada tema incluye las preguntas de las Hojas de Problemas y del examen de práctica que le corresponden, resueltas. Usan unidades SI, como los apuntes; Saha, $f_{12}$ y las densidades de partículas van en cgs, como en las clases.

### Prueba 2: Rybicki & Lightman, capítulos 2–4

| PDF | Capítulo | Temas |
|---|---|---|
| `Cap2_TeoriaCamposRadiacion.pdf` | 2. Teoría básica de campos de radiación | Leyes de conservación (Poynting, tensor de Maxwell), ondas planas, espectro, polarización y parámetros de Stokes, potenciales y gauge |
| `Cap3_RadiacionCargasMovimiento.pdf` | 3. Radiación de cargas en movimiento | Liénard–Wiechert, campo de una carga uniforme, Larmor, aproximación dipolar, dispersión de Thomson |
| `Cap4_CovarianciaRelativista.pdf` | 4. Covariancia relativista y cinemática | Transformaciones de Lorentz, aberración y Doppler, cuadrivectores, campos de una carga uniforme, emisión de partículas relativistas (*beaming*) |

### Prueba 3: Rybicki & Lightman, capítulos 5–7

| PDF | Capítulo | Temas |
|---|---|---|
| `Cap5_Bremsstrahlung.pdf` | 5. Bremsstrahlung | Emisión y absorción libre–libre, factor de Gaunt, bremsstrahlung relativista. *Complementos:* regiones HII (Strömgren, espectro de radio) y emisión del gas caliente del ISM (función de enfriamiento) |
| `Cap6_Sincrotron.pdf` | 6. Radiación sincrotrón | Potencia, frecuencia crítica, espectro $F(x)$, leyes de potencias, polarización, autoabsorción, enfriamiento. *Complemento:* chorros relativistas |
| `Cap7_Compton.pdf` | 7. Dispersión Compton | Klein–Nishina, Compton inverso (potencia y espectro), parámetro $y$, ecuación de Kompaneets, Comptonización. *Aplicaciones:* efecto SZ, catástrofe Compton |

## Formato de los resúmenes (Pruebas 2 y 3)

Cada PDF por capítulo sigue la misma estructura:

1. **Síntesis**: la línea argumental del capítulo en una página.
2. **Resumen por secciones**, con la notación y las unidades gaussianas (cgs) del libro.
3. **Formulario** en recuadros, listo para consultar.
4. **Ejercicios resueltos**:
   - todos los problemas del final del capítulo que corresponden a los contenidos evaluados;
   - ejercicios complementarios tipo examen;
   - una lista de errores típicos.

Los gráficos se generan con Python. Las secciones que no vienen de Rybicki & Lightman van marcadas como **complemento** (regiones HII, gas caliente del ISM, jets).

Los resúmenes de la Prueba 1 tienen la misma estructura con dos diferencias: el resumen va por clase y no por sección del libro, y los ejercicios resueltos son las Hojas de Problemas, el examen de práctica y los problemas propuestos en las clases.

## Recompilar los resúmenes

Requisitos:
- Una distribución LaTeX con `pdflatex`. Se usó MiKTeX.
- Python 3 con `numpy`, `scipy` y `matplotlib`.

Desde la carpeta `src/` de la prueba correspondiente:

```bash
python figuras.py
```

```bash
pdflatex Cap5_Bremsstrahlung.tex
```

`figuras.py` escribe las figuras en `src/fig/`. Compila cada `.tex` dos veces para que se actualice el índice. El estilo común (colores, cajas y portada) está en `estilo.sty`.
