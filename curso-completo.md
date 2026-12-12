# Series de tiempo

> Datos que dependen de su pasado: estacionariedad y autocorrelación, procesos AR, MA y ARMA, la representación espectral, ARIMA y modelos estacionales, la metodología de Box y Jenkins (identificación, estimación, diagnóstico) y la predicción con sus intervalos, con las demostraciones en el espacio de Hilbert de las variables de varianza finita.

Autor: Alexander A. Ramírez M.. Licencia: CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es). Sitio: https://aaramirez.github.io/mate-series-de-tiempo/

---

# Tabla de contenido

*Los 11 capítulos con sus secciones y sus laboratorios.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/temario.html.

El material de Matemática está en proceso de curado: puede tener errores.

## Parte 1 · Qué es una serie de tiempo

Una sola realización de un proceso, la estacionariedad que permite aprender de ella y la predicción lineal como proyección.

### 01. Series de tiempo, estacionariedad y autocorrelación

Una serie como realización de un proceso, la estacionariedad y la función de autocorrelación.

- Ejemplos: demanda eléctrica, pasajeros, temperatura y precios
- Procesos estocásticos y series de tiempo: una sola trayectoria observada
- Estacionariedad estricta y en sentido amplio
- La función de autocovarianza y sus propiedades: definida no negativa
- El proceso de ruido blanco
- Estimadores de la autocovarianza y la autocorrelación, y sus bandas
- Ergodicidad: por qué una sola serie alcanza

**Laboratorios**

- Genera ruido blanco, un paseo al azar y una serie con tendencia, y mira sus funciones de autocorrelación muestrales lado a lado
- Mueve el retardo y mira el diagrama de dispersión de Xₜ contra Xₜ₋ₖ junto al valor de la autocorrelación
- Empareja series y correlogramas: el laboratorio muestra cuatro series y cuatro autocorrelaciones revueltas; predice qué va con qué y compruébalo
- Un contraejemplo de ergodicidad: compara el promedio de una trayectoria larga con el de muchas trayectorias en un instante, y mira cómo fallan cuando la media del proceso es aleatoria

**Prácticas**

- Con `statsmodels.graphics.tsaplots.plot_acf` o `acf` en R, compara la autocorrelación muestral de 200 valores de ruido blanco con las bandas ±1,96/√n. Qué observar: que alrededor de 1 de cada 20 retardos cruza la banda aunque no haya ninguna dependencia

**La idea clave:** La estacionariedad permite promediar en el tiempo lo que no se puede promediar entre trayectorias.

### 02. Estimación y supresión de la tendencia y la estacionalidad

Separar la serie en tendencia, componente estacional y resto, o quitarlas con diferencias.

- El modelo clásico de descomposición: aditivo y multiplicativo
- Estimar la tendencia: ajuste polinomial y medias móviles
- Estimar la estacionalidad: promedios por estación
- El operador de diferencias y el operador de retardo
- Diferenciar para quitar tendencias polinomiales, demostrado
- Descomposición STL

**Laboratorios**

- La demanda eléctrica descompuesta: mueve el ancho de la media móvil y mira cómo se reparte la serie entre tendencia y resto
- Aplica ∇ y ∇₁₂ en orden distinto y mira cómo queda la serie y su autocorrelación
- Diferencias de un polinomio: aplica ∇ a una tendencia cúbica sin ruido y mira la tabla de diferencias llegar a una constante en el tercer paso
- Aditivo contra multiplicativo: haz que la amplitud estacional crezca con el nivel y mira cuál descomposición deja un resto limpio y qué hace el logaritmo

**Prácticas**

- Descompón una serie mensual con `statsmodels.tsa.seasonal.STL` y con `stl` en R. Qué observar: si el resto parece ruido o todavía tiene estructura en su autocorrelación

**La idea clave:** Lo que no es estacionario se modela aparte o se quita con diferencias, y lo que queda se modela como proceso estacionario.

### 03. La predicción lineal en el espacio de Hilbert L²

El mejor predictor lineal es una proyección ortogonal, y de ahí sale la autocorrelación parcial.

- Las variables de varianza finita como espacio de Hilbert (desarrollado en Álgebra lineal avanzada)
- La esperanza condicional como el mejor predictor y la proyección como el mejor predictor lineal
- Las ecuaciones de predicción y la matriz de Toeplitz
- La función de autocorrelación parcial definida por proyecciones
- Convergencia en media cuadrática de sumas infinitas
- El teorema de descomposición de Wold (enunciado)

**Laboratorios**

- Proyecta Xₙ₊₁ sobre el pasado en un dibujo de vectores: agrega un retardo cada vez y mira cómo baja el error de predicción
- La autocorrelación parcial como la correlación que queda después de quitar los retardos intermedios
- Las ecuaciones de predicción paso a paso: elige una autocorrelación y mira la matriz de Toeplitz, su solución y el error de predicción
- Un contraejemplo: propón una autocovarianza que no es definida no negativa y mira la matriz de Toeplitz con un valor propio negativo y un error de predicción imposible

**Prácticas**

- Resuelve con `scipy.linalg.solve_toeplitz` las ecuaciones de predicción de un AR(2) para órdenes 1 a 6 y compara con `statsmodels.tsa.stattools.pacf`. Qué observar: que los coeficientes de orden mayor que 2 dan cero

**La idea clave:** Predecir linealmente es proyectar sobre el pasado: el error de predicción es ortogonal a todo lo que se observó.

## Parte 2 · Procesos estacionarios

Los modelos AR, MA y ARMA, sus condiciones de causalidad e invertibilidad y su lectura en el dominio de la frecuencia.

### 04. Procesos lineales, autorregresivos y de promedios móviles

Construir dependencia filtrando ruido blanco: hacia el pasado de la serie o hacia el pasado del ruido.

- Procesos lineales generales y los filtros lineales
- Promedios móviles MA(q) y de orden infinito
- Autorregresivos AR(1) y AR(p)
- Ecuaciones en diferencias lineales con coeficientes constantes (repaso)
- La autocorrelación del AR decae, la del MA se corta: demostrado
- La autocorrelación parcial se corta en el AR y decae en el MA

**Laboratorios**

- Mueve φ de un AR(1) de −0,99 a 0,99 y mira la serie, su autocorrelación y qué pasa al llegar a 1
- Un MA(2): mueve θ₁ y θ₂ y mira cómo la autocorrelación se anula después del retardo 2
- El filtro lineal: pasa ruido blanco por un filtro cuyos coeficientes arrastras y mira la serie que sale
- Ecuaciones en diferencias: mueve las raíces del polinomio característico y mira la solución homogénea como una exponencial que decae o como una oscilación amortiguada

**Prácticas**

- Simula con `statsmodels.tsa.arima_process.ArmaProcess` un AR(2) y un MA(2) y compara su `acf` y `pacf` teóricas con las muestrales. Qué observar: el corte en la autocorrelación parcial del AR y en la autocorrelación del MA

**La idea clave:** El AR tiene memoria larga que se desvanece; el MA tiene memoria corta y exacta.

### 05. Procesos ARMA causales e invertibles

Juntar AR y MA, y saber cuándo el modelo tiene sentido mirando las raíces de dos polinomios.

- El modelo ARMA(p, q) y sus polinomios
- Causalidad: las raíces de φ fuera del círculo unitario, demostrado
- Invertibilidad: las raíces de θ fuera del círculo unitario
- Raíces comunes y redundancia de parámetros
- Cálculo de la autocovarianza de un ARMA(p, q)
- Cálculo de la autocorrelación parcial
- La función generadora de autocovarianzas

**Laboratorios**

- Arrastra las raíces del polinomio AR en el plano complejo y mira cómo cambia la serie: raíces complejas dan ciclos, raíces cerca del círculo dan memoria larga
- Haz coincidir una raíz del AR con una del MA y mira cómo el ARMA(1,1) se vuelve ruido blanco
- La autocovarianza de un ARMA(1,1) paso a paso: la recursión de los coeficientes ψ y la suma que da cada autocovarianza, término a término
- Dos MA(1) con θ y 1/θ: mira que tienen la misma autocorrelación, compara sus series y elige la invertible

**Prácticas**

- Con NumPy calcula las raíces de φ(z) y θ(z) de varios modelos y verifica con `ArmaProcess.isstationary` e `isinvertible`. Qué observar: que la condición coincide con que todas las raíces tengan módulo mayor que 1

**La idea clave:** Un ARMA es causal e invertible si las raíces de sus dos polinomios están fuera del círculo unitario.

### 06. La representación espectral de un proceso estacionario

Ver la serie como una suma de oscilaciones y medir cuánta varianza aporta cada frecuencia.

- Ondas con amplitud aleatoria: el modelo más simple
- El teorema de Herglotz: la autocovarianza como transformada de una distribución espectral
- La densidad espectral y la del ARMA, demostrada
- Filtros lineales en frecuencia: la función de transferencia
- El periodograma
- Propiedades asintóticas del periodograma y por qué hay que suavizarlo

**Laboratorios**

- Mueve los coeficientes de un AR(2) y mira cómo el pico del espectro se corre a la frecuencia del ciclo
- El periodograma de la demanda eléctrica: suavízalo con ventanas de distinto ancho y mira aparecer el pico de 12 meses
- Ondas con amplitud aleatoria: suma dos, cinco o veinte cosenos con fases al azar y mira la serie junto a las rayas de su espectro
- Un filtro en frecuencia: aplica una media móvil de 12 meses y mira cómo su función de transferencia anula la frecuencia anual

**Prácticas**

- Calcula el periodograma con `scipy.signal.periodogram` y una estimación suavizada con `scipy.signal.welch` sobre un AR(2) simulado, y compáralos con la densidad teórica. Qué observar: que el periodograma crudo no se acerca a la curva al crecer n y el suavizado sí

**La idea clave:** Autocovarianza y espectro son la misma información: una mide la dependencia en el tiempo, la otra en la frecuencia.

## Parte 3 · Más allá de la estacionariedad

Tendencias y estaciones que se quitan con diferencias, y los modelos que lo hacen dentro del modelo.

### 07. Procesos integrados: ARIMA

Series que se vuelven estacionarias al diferenciarlas: el paseo al azar y sus parientes.

- Raíces unitarias y el paseo al azar (desarrollado en Procesos estocásticos)
- El modelo ARIMA(p, d, q)
- Tres formas explícitas: en diferencias, de *shocks* aleatorios e invertida
- Procesos de promedios móviles integrados y el suavizamiento exponencial
- Tendencia determinística frente a tendencia estocástica
- Sobrediferenciar: lo que pasa si se diferencia de más

**Laboratorios**

- Mueve φ hasta 1 en un AR(1) y mira cómo la serie deja de volver a su media y la autocorrelación muestral decae lentísimo
- Diferencia una, dos y tres veces una serie y mira cuándo aparece un MA no invertible
- El suavizamiento exponencial como IMA(1,1): mueve α y mira la predicción como un promedio ponderado del pasado y el θ que le corresponde
- Tendencia determinística o estocástica: genera las dos con la misma semilla, aplica un choque y mira cómo una lo olvida y la otra lo arrastra para siempre

**Prácticas**

- Simula una tendencia lineal más ruido y un paseo al azar con deriva, y compara su autocorrelación antes y después de diferenciar. Qué observar: que diferenciar la tendencia determinística introduce un MA con raíz unitaria

**La idea clave:** Una raíz unitaria hace que los choques no se olviden; diferenciar la quita.

### 08. Procesos estacionales: SARIMA

Dependencia que se repite cada 12 meses: diferencias estacionales y el modelo multiplicativo.

- El concepto de estacionalidad y sus tipos: determinística y estocástica
- Autocorrelación y autocorrelación parcial de procesos estacionales
- La diferenciación estacional
- El modelo multiplicativo SARIMA(p, d, q)(P, D, Q)ₛ
- El modelo de las líneas aéreas

**Laboratorios**

- Mueve Θ y θ del modelo de las líneas aéreas y mira la autocorrelación con picos en 1, 11, 12 y 13
- Compara una estacionalidad determinística con una estocástica: mira cómo cambia el patrón de un año a otro
- El SARIMA multiplicativo desarmado: expande (1 − θB)(1 − ΘB¹²) y mira los coeficientes que aparecen en los retardos 1, 12 y 13
- Un AR estacional puro: mueve Φ y mira la autocorrelación con picos en 12, 24 y 36 que decaen, y la parcial que se corta en 12

**Prácticas**

- Ajusta un SARIMA(0,1,1)(0,1,1)₁₂ a la serie clásica de pasajeros con `statsmodels.tsa.statespace.SARIMAX` y con `arima` en R. Qué observar: que las estimaciones coinciden y que los residuos ya no muestran picos en el retardo 12

**La idea clave:** La estacionalidad es dependencia a distancia s, y se modela con los mismos polinomios evaluados en Bˢ.

## Parte 4 · El ciclo de Box y Jenkins

Identificar, estimar, diagnosticar y predecir: la metodología completa aplicada a la demanda eléctrica.

### 09. Identificación del modelo

Decidir transformaciones, diferencias y órdenes a partir de los datos.

- La transformación que estabiliza la varianza: Box-Cox
- La transformación que estabiliza la media: el orden de diferenciación regular y estacional
- Contrastes de raíces unitarias: Dickey-Fuller y Dickey-Fuller aumentado
- Por qué la t de Dickey-Fuller no sigue una t
- Identificar la estructura ARMA con la autocorrelación y la autocorrelación parcial
- La autocorrelación extendida y otras ayudas

**Laboratorios**

- La distribución del estadístico de Dickey-Fuller simulada contra la t de Student: mira lo corrida que está
- El juego de identificar: una serie misteriosa, sus dos correlogramas y tú eliges p y q
- Box-Cox sobre la demanda: mueve λ y mira cómo la amplitud estacional deja de crecer con el nivel
- Dickey-Fuller aumentado: agrega retardos a la regresión auxiliar y mira cómo cambian el estadístico y la decisión sobre una serie AR(2) con raíz unitaria

**Prácticas**

- Aplica `statsmodels.tsa.stattools.adfuller` y `kpss` a la demanda eléctrica en niveles, en logaritmos y diferenciada. Qué observar: que las dos pruebas tienen hipótesis nulas opuestas y cuándo coinciden en el veredicto

**La idea clave:** Primero se hace estacionaria la serie, luego se leen los correlogramas para proponer los órdenes.

### 10. Estimación de parámetros y selección del modelo

De Yule-Walker a la máxima verosimilitud exacta con el filtro de Kalman, y cómo elegir entre modelos.

- Las ecuaciones de Yule-Walker
- El algoritmo de Durbin-Levinson
- Mínimos cuadrados y máxima verosimilitud condicional
- Máxima verosimilitud exacta: el algoritmo de innovaciones
- La forma de espacio de estados y la estimación recursiva con el filtro de Kalman
- Propiedades asintóticas y eficiencia de los estimadores
- Criterios de selección: AIC de Akaike y BIC de Schwarz

**Laboratorios**

- Durbin-Levinson paso a paso: mira cómo cada orden reutiliza el anterior y produce la autocorrelación parcial
- AIC y BIC sobre una rejilla de órdenes (p, q): mira cuál elige cada uno al cambiar el tamaño de la muestra
- Yule-Walker contra máxima verosimilitud: simula con semilla fija un AR(1) con φ cerca de 1 y mira qué estimador se sesga más con pocas observaciones
- El filtro de Kalman paso a paso: predice, observa y corrige sobre una serie con meses faltantes y mira cómo se ensancha la incertidumbre en el hueco

**Prácticas**

- Estima un ARMA(1,1) con `ARIMA(...).fit()` de `statsmodels` (máxima verosimilitud por Kalman) y un AR(2) con `yule_walker`, y compara con `arima` en R. Qué observar: que Yule-Walker es rápido pero menos eficiente cerca de la raíz unitaria

**La idea clave:** Escribir el modelo en espacio de estados convierte la verosimilitud exacta en una recursión del filtro de Kalman.

### 11. Diagnóstico y predicción

Comprobar que los residuos son ruido blanco y pronosticar con intervalos honestos.

- Los residuos deben parecer ruido blanco
- Contrastes de autocorrelación: Box-Pierce y Ljung-Box
- Otros contrastes: normalidad, atípicos y sobreajuste
- Predicción recursiva de un ARMA con el algoritmo de innovaciones
- Predicciones puntuales y el error de predicción a h pasos
- Intervalos de predicción: gaussianos, de muestras grandes y por remuestreo
- Evaluar el pronóstico fuera de la muestra

**Laboratorios**

- Pronostica la demanda del año siguiente: mueve el horizonte y mira cómo el abanico de los intervalos se abre y, en un modelo estacionario, se estabiliza
- Quita un término al modelo y mira cómo la prueba de Ljung-Box detecta lo que falta
- Origen móvil: evalúa el pronóstico con una ventana que avanza y mira el error a 1, 6 y 12 meses
- Abanico gaussiano contra remuestreo: con residuos asimétricos, compara los intervalos de predicción de los dos métodos
- Predice el próximo mes: escribe tu pronóstico de la demanda y compáralo con el del modelo y con el valor real

**Prácticas**

- Con `acorr_ljungbox` y `get_forecast` de `statsmodels`, o con `checkresiduals` y `forecast` en R, diagnostica el modelo final y pronostica 12 meses; compara con los datos reservados. Qué observar: cuántos meses reales caen dentro del intervalo del 95 %

**La idea clave:** Un modelo está listo cuando sus residuos ya no tienen nada que predecir, y su pronóstico vale tanto como su intervalo.
