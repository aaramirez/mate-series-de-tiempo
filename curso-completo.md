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

---

# Series de tiempo, estacionariedad y autocorrelación

*La demanda de electricidad de un país, mes a mes durante veinte años, no se parece a veinte años de tiradas de una moneda: cada mes se parece muchísimo al anterior (su autocorrelación en el retardo 1 es 0,972) y también al mismo mes del año pasado (0,867 en el retardo 12). Ese parecido rompe el supuesto de observaciones independientes, pero es justamente lo que permite predecir. Este capítulo fija el lenguaje de todo el curso: una serie es **una sola trayectoria** de un proceso estocástico; la **estacionariedad** dice qué debe conservarse en el tiempo para que una sola trayectoria enseñe algo; la **autocovarianza** mide la dependencia y es siempre una función par y definida no negativa (se demuestra, y se enuncia que toda función así lo es); el **ruido blanco** es la serie sin nada que predecir; los estimadores muestrales traen sus bandas de ±1,96/√n, que dejan fuera por azar 1 de cada 20 retardos; y la **ergodicidad** explica por qué, a veces, un solo recorrido largo alcanza y, a veces, no.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html.

El material de Matemática está en proceso de curado: puede tener errores.

En casi toda la estadística elemental las observaciones son **independientes**. Una **serie de tiempo** (*time series*) es lo contrario: observaciones ordenadas en el tiempo en las que lo de hoy depende de lo de ayer. Eso rompe las fórmulas habituales (la varianza de un promedio, los intervalos de confianza) y a la vez permite **pronosticar**: si el pasado informa sobre el futuro, se puede aprovechar. El curso construye los modelos de esa dependencia, con la teoría demostrada.

*Diagrama: **La ruta de un análisis de series de tiempo.** Graficar, transformar, quitar la tendencia y la estación, modelar lo que queda y pronosticar; si lo que queda todavía tiene autocorrelación, se vuelve atrás. Debajo de cada paso, los capítulos del curso que lo desarrollan. Este capítulo es el paso 1 y el vocabulario de todos los demás.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-1))

Se usa la notación de todo el curso: un proceso $\{X_t\}$, una serie observada $x_1,\dots,x_n$; la demanda de electricidad es $y_t$ (en GWh) y su logaritmo $\log y_t$. El ruido blanco es $Z_t$, la media $\mu$, la autocovarianza $\gamma(h)$ y la autocorrelación $\rho(h)$, con sombrero ($\hat\gamma$, $\hat\rho$) cuando se estiman. Los enunciados de este capítulo llevan el prefijo `st01-`.

## Ejemplos: demanda eléctrica, pasajeros, temperatura y precios

> **Imagínalo así.** Un médico no mide la temperatura de un paciente una sola vez: la sigue durante días. Un número aislado dice poco; la **curva** dice si sube, si baja, si oscila con la hora del día. Una serie de tiempo es esa curva: lo que importa no es cada valor sino cómo se encadenan.

El curso recorre **cuatro series**. Tres son **ficticias** y una es real, y conviene decirlo desde ahora para no confundir cifras inventadas con datos del mundo.

*Diagrama: **Las cuatro series del curso.** La demanda mensual de electricidad (arriba a la izquierda) tiene tendencia, estación de verano y una caída en 2020; el 2024 sombreado se reserva para evaluar el pronóstico. Los pasajeros aéreos (arriba a la derecha) crecen y su estación crece con ellos. La temperatura (abajo a la izquierda) oscila con el año sin tendencia. El índice de la bolsa (abajo a la derecha) no muestra estación ni tendencia clara.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-2))

- **La demanda de electricidad** es la serie que recorre el curso: la demanda mensual de un **país ficticio** (el mismo de [Análisis multivariante](https://aaramirez.github.io/mate-multivariante/): unos 20 millones de habitantes y una ciudad mayor, **La Capital**), de enero de 2005 a diciembre de 2024, 240 meses, en gigavatios-hora (GWh). Todo es inventado. El total anual pasa de 43 832 GWh en 2005 a 78 004 en 2023 y 79 958 en 2024 (un 3 % anual). El verano (julio y agosto) es el pico, por el aire acondicionado; diciembre y enero tienen un repunte menor, y marzo, abril y noviembre son los meses bajos. Va de 3 451 GWh (marzo de 2005) a 7 319 (agosto de 2024). En **abril, mayo y junio de 2020** un choque transitorio (el confinamiento) la baja. **2024 se reserva**: los modelos se ajustan con 2005–2023 (228 meses) y el último año mide el pronóstico.

Juntas recorren los fenómenos del curso: la **tendencia** (*trend*; demanda, pasajeros), la **estacionalidad** (*seasonality*; todas menos el índice), la variación que **crece con el nivel** (en la demanda, la diferencia entre el mes más alto y el más bajo de cada año va de 548 GWh en 2005 a 1 099 en 2024), un **choque** (2020) y, en el índice, una dependencia casi sin estructura. En las prácticas se usan con `series.py`, que la práctica de la sección 6 baja a la carpeta `series`.

## Procesos estocásticos y series de tiempo: una sola trayectoria observada

> **Imagínalo así.** Imagina que el clima de los últimos veinte años fuera uno de los muchos «veinte años» que pudieron haber ocurrido con las mismas leyes de la naturaleza. Solo vivimos uno. Una serie de tiempo es ese único recorrido; el proceso es la máquina que pudo haber producido muchos.

Un **proceso estocástico** (*stochastic process*) es una familia de variables aleatorias indexada por el tiempo. Aquí el tiempo es discreto ($t=\dots,-1,0,1,2,\dots$); el [curso de Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/01-que-es-un-proceso.html) trata el caso general.

**Definición 1.1** (proceso estocástico y trayectoria). Un **proceso estocástico** es una familia $\{X_t:\ t\in\mathbb Z\}$ de variables aleatorias definidas en un mismo espacio de probabilidad $(\Omega,\mathcal F,P)$. Para cada $\omega\in\Omega$ fijo, la sucesión $t\mapsto X_t(\omega)$ es una **trayectoria** o **realización** (*sample path*, *realization*). Una **serie de tiempo** $x_1,\dots,x_n$ es un tramo $x_t=X_t(\omega_0)$ de **una** trayectoria, la que el azar produjo.

La definición dice dos cosas a la vez. Visto «hacia abajo», en un instante $t$ fijo, $X_t$ es una variable aleatoria con su distribución. Visto «hacia el lado», para un $\omega$ fijo, es una función del tiempo. La estadística de las series tiene un problema de fondo: **de cada $X_t$ solo se observa un valor**.

*Diagrama: **Un proceso y su trayectoria observada.** Seis trayectorias del mismo proceso (la más gruesa es la que se llega a observar). En el instante $t_0$ hay una variable aleatoria $X_{t_0}$ con seis valores posibles aquí dibujados, pero la serie real solo aporta uno.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-3))

Para que sea posible hacer algo hace falta un **supuesto de regularidad**: que el mecanismo no cambie con el tiempo, de modo que los tramos de la misma trayectoria sean réplicas unos de otros. Eso es la estacionariedad. Los **momentos** son la media $\mu_t=E\,X_t$ y la covarianza $\gamma(s,t)=\operatorname{Cov}(X_s,X_t)$, que exigen $E\,X_t^2<\infty$: se trabaja con procesos de **varianza finita**.

**Ejemplo 1.2** (tres procesos para tener a mano). Sea $Z_t$ una sucesión de variables independientes con media 0 y varianza $\sigma^2$.

(a) El **ruido blanco** $X_t=Z_t$: $\mu_t=0$ y $\gamma(s,t)=\sigma^2$ si $s=t$ y $0$ si no.

(b) El **paseo al azar** (*random walk*) $S_t=Z_1+\cdots+Z_t$: $\mu_t=0$ y, para $s\le t$, $\gamma(s,t)=\operatorname{Cov}(S_s,S_t)=\sigma^2\min(s,t)$, porque los sumandos comunes son los $s$ primeros y los demás no aportan covarianza. En particular $\operatorname{Var}S_t=t\sigma^2$: crece sin parar. Es el [paseo al azar](https://aaramirez.github.io/mate-procesos-estocasticos/02-paseo-al-azar.html) del otro curso, y en el capítulo 7 será el prototipo de la no estacionariedad.

(c) La **tendencia más ruido** $X_t=a+bt+Z_t$: $\mu_t=a+bt$ y la misma covarianza del ruido blanco.

## Estacionariedad estricta y en sentido amplio

> **Imagínalo así.** Un metrónomo marca un compás: da igual en qué momento se mire un tramo de diez golpes, es el mismo tramo. Un proceso **estacionario** es uno cuyo «compás estadístico» no cambia con el tiempo; la fecha en que se empieza a mirar no importa, solo la distancia entre los puntos que se comparan.

**Definición 1.3** (estacionariedad estricta). Un proceso $\{X_t\}$ es **estrictamente estacionario** (*strictly stationary*) si, para todo $k$, todos los instantes $t_1,\dots,t_k$ y todo desplazamiento $h$, los vectores $(X_{t_1},\dots,X_{t_k})$ y $(X_{t_1+h},\dots,X_{t_k+h})$ tienen la misma distribución conjunta.

La estacionariedad estricta pide toda la distribución y casi nunca se puede comprobar con una serie. El curso usa una versión que solo pide los dos primeros momentos.

**Definición 1.4** (estacionariedad en sentido amplio). Un proceso $\{X_t\}$ con $E\,X_t^2<\infty$ es **estacionario en sentido amplio** o **en covarianza** (*weakly stationary*, *covariance stationary*) si (i) $E\,X_t=\mu$ no depende de $t$, y (ii) $\operatorname{Cov}(X_{t+h},X_t)$ no depende de $t$ para cada $h$. A esa función de $h$ se la llama $\gamma(h)$.

**En este curso, «estacionario» significa estacionario en sentido amplio**, salvo que se diga lo contrario. Las dos nociones se relacionan así.

**Proposición 1.5** (estricta implica amplia (con varianza finita)). Si $\{X_t\}$ es estrictamente estacionario y $E\,X_t^2<\infty$, entonces es estacionario en sentido amplio. El recíproco es falso en general; es cierto para los **procesos gaussianos** (con todas sus distribuciones finito-dimensionales normales).

**Demostración · [Proposición 1.5](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#st01-prop-estricta-amplia).** Con $k=1$ y $k=2$ en la definición estricta: $X_t$ y $X_{t+h}$ tienen la misma distribución, luego la misma media y la misma varianza (finitas por hipótesis), y la media $\mu$ no depende de $t$. Con $k=2$, el par $(X_{t+h},X_t)$ tiene la misma distribución que $(X_{s+h},X_s)$ para cualesquiera $s,t$ (se desplaza el par entero $s-t$ unidades), así que su covarianza es la misma y solo depende de $h$. Para el recíproco, un vector normal queda determinado por su vector de medias y su matriz de covarianzas, y en un proceso gaussiano en sentido amplio esos objetos para $(X_{t_1+h},\dots,X_{t_k+h})$ y para $(X_{t_1},\dots,X_{t_k})$ coinciden. Que en general no vale lo contrario lo muestra el ejemplo siguiente. $\blacksquare$

∎

**Ejemplo 1.6** (estacionario en sentido amplio pero no estricto). Sean $\{W_t\}$ variables independientes con $W_t\sim N(0,1)$ si $t$ es par y $W_t=E_t-1$ con $E_t\sim\mathrm{Exp}(1)$ si $t$ es impar. Todas tienen media 0 y varianza 1 y son no correlacionadas, de modo que el proceso es estacionario en sentido amplio ($\gamma(0)=1$ y $\gamma(h)=0$ si no). Pero la distribución de $W_t$ cambia de normal a exponencial desplazada entre un instante y el siguiente, así que no es estrictamente estacionario.

Con la definición a mano, se clasifican los procesos del ejemplo anterior.

- El **ruido blanco** es estacionario: media 0, $\gamma(0)=\sigma^2$, $\gamma(h)=0$.
- El **paseo al azar** no: $\operatorname{Var}S_t=t\sigma^2$ crece con el tiempo.
- La **tendencia más ruido** no: la media $a+bt$ depende de $t$.
- Una **onda con amplitud aleatoria**, $X_t=A\cos\omega t+B\sin\omega t$ con $A,B$ no correlacionadas, media 0 y varianza $\sigma^2$, sí (ejercicio 3).
- El **ruido con media aleatoria** $X_t=A+Z_t$, con $A$ fija en toda la trayectoria, también; en la última sección es el ejemplo de lo que no se puede promediar.

*Diagrama: **Estacionario y no estacionario.** Diez trayectorias de tres procesos y, en cada instante, la media y una banda de ±2 desviaciones típicas calculadas sobre las trayectorias. En el ruido blanco la media y la banda no se mueven. En el paseo al azar la banda se ensancha como $\sqrt t$. En la tendencia más ruido la banda es constante, pero la media sube.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-4))

**Observación 1.7** (qué se le pide a una serie real). La estacionariedad es una propiedad del **proceso**, no de la gráfica; pero una serie con **tendencia clara**, **estación marcada** o dispersión que **crece** no sale de un proceso estacionario. La demanda no lo es; los siguientes capítulos la transforman (logaritmo, diferencias, quitar la estación) hasta que **lo que quede** lo parezca.

## La función de autocovarianza y sus propiedades: definida no negativa

> **Imagínalo así.** Si la lluvia de hoy y la de ayer se parecen, y la de hoy y la de anteayer se parecen un poco menos, la **autocovarianza** es esa lista de parecidos por distancia: cuánto se parecen dos mediciones separadas por un día, por dos, por tres… Para un proceso estacionario, esa lista basta para describir toda la dependencia lineal.

**Definición 1.8** (autocovarianza y autocorrelación). Sea $\{X_t\}$ estacionario con media $\mu$. Su **función de autocovarianza** (*autocovariance function*, ACVF) es

$$
\gamma(h)=\operatorname{Cov}(X_{t+h},X_t)=E\bigl[(X_{t+h}-\mu)(X_t-\mu)\bigr],\qquad h\in\mathbb Z,\tag{1.1}
$$

y su **función de autocorrelación** (*autocorrelation function*, ACF) es $\rho(h)=\gamma(h)/\gamma(0)=\operatorname{Corr}(X_{t+h},X_t)$. El entero $h$ es el **retardo** (*lag*). Con $n$ instantes consecutivos, la **matriz de autocovarianzas** es $\Gamma_n=[\gamma(i-j)]_{i,j=1}^n$, que es de **Toeplitz** (*Toeplitz matrix*): constante a lo largo de cada diagonal.

Note que $\gamma(0)=\operatorname{Var}X_t$ es la varianza común. La propiedad central de la autocovarianza es doble: es **par** y es **definida no negativa** (*non-negative definite*).

**Teorema 1.9** (propiedades de la autocovarianza). Sea $\gamma$ la autocovarianza de un proceso estacionario. Entonces (i) $\gamma(0)\ge0$; (ii) $|\gamma(h)|\le\gamma(0)$ para todo $h$, es decir, $|\rho(h)|\le1$; (iii) $\gamma(-h)=\gamma(h)$ (es **par**); (iv) $\gamma$ es **definida no negativa**: para todo $n$, todos los enteros $t_1,\dots,t_n$ y todo $a\in\mathbb R^n$,

$$
\sum_{i=1}^n\sum_{j=1}^na_ia_j\,\gamma(t_i-t_j)\ \ge\ 0 ,\tag{1.2}
$$

es decir, $\Gamma_n$ es simétrica con valores propios no negativos.

**Demostración · [Teorema 1.9](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#st01-teo-acv).** (i) $\gamma(0)=\operatorname{Var}X_t\ge0$. (ii) Por la desigualdad de Cauchy-Schwarz, $|\operatorname{Cov}(X_{t+h},X_t)|\le\sqrt{\operatorname{Var}X_{t+h}\operatorname{Var}X_t}=\gamma(0)$, pues las dos varianzas valen $\gamma(0)$. (iii) Como $\gamma$ no depende de $t$, se puede evaluar en $t'=t-h$: $\gamma(-h)=\operatorname{Cov}(X_{t-h},X_t)=\operatorname{Cov}(X_{t'},X_{t'+h})=\gamma(h)$, porque la covarianza es simétrica. (iv) Sea $W=\sum_ia_iX_{t_i}$. Su varianza es no negativa y, por bilinealidad,

$$
0\le\operatorname{Var}W=\sum_{i,j}a_ia_j\operatorname{Cov}(X_{t_i},X_{t_j})=\sum_{i,j}a_ia_j\gamma(t_i-t_j).
$$

La covarianza $\operatorname{Cov}(X_{t_i},X_{t_j})$ depende solo de la diferencia $t_i-t_j$, y por (iii) da lo mismo el signo. Como la forma cuadrática $a^\top\Gamma_na$ es no negativa para todo $a$ y $\Gamma_n$ es simétrica, sus valores propios son no negativos. $\blacksquare$

∎

*Diagrama: **La matriz $\Gamma_n$.** Con $\gamma(h)=0{,}6^{|h|}$ se obtiene una matriz simétrica y constante a lo largo de cada diagonal (cada color es una diagonal). A la derecha, la condición que cumple toda autocovarianza ($a^\top\Gamma a=\operatorname{Var}\bigl(\sum a_iX_i\bigr)\ge0$) y una función par con $|\gamma(h)|\le\gamma(0)$ que **no** la cumple: tiene un valor propio negativo.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-5))

La condición (ii) no basta: que una función sea par y acotada por $\gamma(0)$ no la hace una autocovarianza. Lo muestra un ejemplo.

**Ejemplo 1.10** (una función par que no es autocovarianza). Sea $\gamma(0)=1$, $\gamma(\pm1)=\rho$ y $\gamma(h)=0$ si $|h|\ge2$. Se cumple $|\gamma(h)|\le\gamma(0)$ para $|\rho|\le1$, pero $\gamma$ es definida no negativa si y solo si $|\rho|\le\tfrac12$. En efecto, si $\rho>\tfrac12$, con $a_i=(-1)^i$ y $n$ instantes consecutivos,

$$
a^\top\Gamma_na=n+2\rho\sum_{i=1}^{n-1}a_ia_{i+1}=n-2\rho(n-1),
$$

que es negativo en cuanto $n>2\rho/(2\rho-1)$; si $\rho<-\tfrac12$ se usa $a_i=1$ y sale $n+2\rho(n-1)<0$. Recíprocamente, si $|\rho|\le\tfrac12$, la ecuación $\rho\theta^2-\theta+\rho=0$ tiene una raíz real $\theta$ y el proceso $X_t=Z_t+\theta Z_{t-1}$ tiene esas autocovarianzas ($\gamma(0)=\sigma^2(1+\theta^2)$ y $\gamma(1)=\sigma^2\theta$, con $\sigma^2$ ajustada). Con $\rho=0{,}8$ y $n=3$, los valores propios de $\Gamma_3$ son $1+0{,}8\sqrt2\approx2{,}13$, $1$ y $1-0{,}8\sqrt2\approx-0{,}13$.

Entonces ¿qué funciones son autocovarianzas? Exactamente las que cumplen (iii) y (iv); el recíproco del teorema se enuncia sin demostración completa.

**Teorema 1.11** (toda función par definida no negativa es una autocovarianza). Sea $\gamma:\mathbb Z\to\mathbb R$ par y definida no negativa. Entonces existe un proceso gaussiano estacionario de media 0 cuya autocovarianza es $\gamma$.

*Idea de la demostración.* Para cada conjunto finito de instantes se define la ley $N\bigl(0,[\gamma(t_i-t_j)]\bigr)$, que existe porque la matriz es simétrica y definida no negativa. Esas leyes son **consistentes** (al quitar un instante se obtiene la submatriz; al permutarlos, se permutan filas y columnas), y el **teorema de extensión de Kolmogorov** fabrica un proceso con esas distribuciones, estacionario porque $\gamma(t_i-t_j)$ solo depende de las diferencias. Moraleja: **no hay otra condición**. Los procesos **AR** (*autoregressive*, autorregresivos), **MA** (*moving average*, de medias móviles) y **ARMA** (los dos juntos), de los capítulos 4 y 5, fabrican funciones que la cumplen.

## El proceso de ruido blanco

> **Imagínalo así.** El ruido blanco es el siseo de una radio sin sintonizar: ningún momento anuncia al siguiente. Si después de explicar una serie lo único que queda es siseo, ya no hay nada más que modelar; la mejor predicción es el promedio de siempre.

**Definición 1.12** (ruido blanco). Un proceso $\{Z_t\}$ es **ruido blanco** (*white noise*) con varianza $\sigma^2$, y se escribe $Z_t\sim\mathrm{RB}(0,\sigma^2)$, si tiene media 0, varianza $\sigma^2$ y **no está correlacionado**: $\gamma(0)=\sigma^2$ y $\gamma(h)=0$ para $h\ne0$. Si además las $Z_t$ son independientes e idénticamente distribuidas, se escribe $Z_t\sim\mathrm{IID}(0,\sigma^2)$. Si son normales, el ruido blanco es **gaussiano**.

Todo $\mathrm{IID}(0,\sigma^2)$ es $\mathrm{RB}(0,\sigma^2)$, pero **no al revés**: no estar correlacionado es más débil que ser independiente. En un proceso gaussiano las dos nociones coinciden (para normales conjuntas, la correlación cero implica independencia).

**Ejemplo 1.13** (ruido blanco sin ser independiente). Sean $\varepsilon_t$ independientes $N(0,1)$ y $Z_t=\varepsilon_t\varepsilon_{t-1}$. Entonces $E\,Z_t=0$, $\operatorname{Var}Z_t=1$ y, para $h\ne0$, $E\,Z_tZ_{t+h}=E[\varepsilon_t\varepsilon_{t-1}\varepsilon_{t+h}\varepsilon_{t+h-1}]=0$, porque al menos uno de los $\varepsilon$ aparece una sola vez. Es ruido blanco. Pero $Z_t$ y $Z_{t+1}$ comparten $\varepsilon_t$ y **no son independientes**: por ejemplo $Z_t^2$ y $Z_{t+1}^2$ sí están correlacionados. Esta clase de dependencia en los cuadrados, invisible para la autocorrelación, es la de los modelos de volatilidad de las finanzas, que están en [Finanzas cuantitativas](https://aaramirez.github.io/finanzas-cuantitativas/temario.html).

El ruido blanco es el **ladrillo** de los demás modelos (un proceso lineal es ruido blanco filtrado, capítulo 4) y el **criterio de parada** de un análisis: los residuos de un buen modelo se le parecen (capítulo 11). Los **rendimientos logarítmicos** del índice, $r_t=\log(I_t/I_{t-1})$, lo imitan: autocorrelación $-0{,}057$ en el retardo 1 y ninguno de los primeros 20 retardos fuera de la banda ($\pm0{,}0877$ con 499 rendimientos). Por eso el índice en niveles es casi un paseo al azar ($\hat\rho(1)=0{,}994$).

*Diagrama: **El ruido blanco como «nada que predecir».** 200 valores de un ruido blanco gaussiano (semilla 2026), su autocorrelación muestral con las bandas de $\pm0{,}139$, y el diagrama de dispersión de cada valor contra el anterior: una nube redonda. De los 20 retardos solo el 4 sale de la banda ($-0{,}169$): uno de 20, como se espera por azar.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-6))

> **Laboratorio interactivo: Genera ruido blanco, un paseo al azar y una serie con tendencia, y mira sus funciones de autocorrelación muestrales lado a lado**
>
> Tres series simuladas con la misma semilla y su correlograma (barras) con las bandas de $\pm1{,}96/\sqrt n$. Mueve la longitud $n$, la desviación $\sigma$, la pendiente de la tendencia $b$ y el número de retardos $H$. Antes de mover nada, ¿cuántos retardos del ruido blanco esperas fuera de la banda con $H=20$? ¿Qué le pasa al correlograma del paseo al azar al alargar la serie? ¿Con qué pendiente $b$ la tendencia se hace invisible para el correlograma, y qué papel juega $\sigma$?
>
> Barras azules: dentro de la banda de ±1,96/√n (línea discontinua); rojas: fuera. Las tres series usan el mismo ruido de base, escalado por σ; el azar sale de un generador con semilla.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-lab-1

Del laboratorio salen tres marcas: el **ruido blanco** tiene un correlograma «plano»; el **paseo al azar** y la **tendencia** tienen autocorrelaciones altas que decaen despacio, y entre esos dos el correlograma no distingue ([capítulo 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html): lo hace una prueba de raíz unitaria).

## Estimadores de la autocovarianza y la autocorrelación, y sus bandas

> **Imagínalo así.** Para saber qué tanto se parecen los días consecutivos no se mira un par: se toman **todos** los pares de días vecinos de la serie, se calcula qué tanto se mueven juntos y se promedia. La autocorrelación muestral es ese promedio; la «banda» es la regla que dice cuánto puede apartarse del cero **solo por azar**.

De la serie $x_1,\dots,x_n$ se estiman la media y las autocovarianzas con sus equivalentes muestrales.

**Definición 1.14** (autocovarianza y autocorrelación muestrales). La **media muestral** es $\bar x=\frac1n\sum_{t=1}^nx_t$. Para $|h|<n$, la **autocovarianza muestral** (*sample autocovariance*) y la **autocorrelación muestral** (*sample autocorrelation*) son

$$
\hat\gamma(h)=\frac1n\sum_{t=1}^{n-|h|}(x_{t+|h|}-\bar x)(x_t-\bar x),\qquad \hat\rho(h)=\frac{\hat\gamma(h)}{\hat\gamma(0)}.\tag{1.3}
$$

La gráfica de $\hat\rho(h)$ contra $h$ es el **correlograma** (*correlogram*).

Obsérvese que el divisor es $n$ y no $n-h$, aunque en la suma haya solo $n-h$ pares. La razón es una propiedad que se demuestra a continuación. La práctica de más abajo calcula esto con `statsmodels` y con R; el diagrama muestra el procedimiento con una serie de cinco valores.

*Diagrama: **Cómo se calcula la autocorrelación muestral.** Se resta la media, se emparejan los valores a distancia $h$, se suman los productos y se divide entre $n$, y se normaliza con $\hat\gamma(0)$. A la derecha, el cálculo a mano con $x=(1,2,4,5,3)$: $\hat\gamma(1)=0{,}6$, $\hat\gamma(0)=2$ y $\hat\rho(1)=0{,}3$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-7))

**Teorema 1.15** (la matriz de autocovarianzas muestrales es definida no negativa). Para cualquier serie $x_1,\dots,x_n$, la matriz $\hat\Gamma_n=[\hat\gamma(i-j)]_{i,j=1}^n$ es definida no negativa. En consecuencia $|\hat\rho(h)|\le1$. Con el divisor $n-h$ en lugar de $n$ esto **no** está garantizado.

**Demostración · [Teorema 1.15](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#st01-teo-gamma-gorro).** Sea $y_t=x_t-\bar x$ y sea $T$ la matriz de $n$ filas y $2n-1$ columnas cuya fila $i$ contiene $y_1,\dots,y_n$ en las columnas $i,\dots,i+n-1$ y ceros en el resto. El producto escalar de las filas $i$ y $j$ (con $h=j-i\ge0$) suma los productos $y_ty_{t+h}$ de los valores que coinciden en columna, es decir, $\sum_{t=1}^{n-h}y_ty_{t+h}=n\hat\gamma(h)$. Entonces $\hat\Gamma_n=\frac1nTT^\top$, y para todo $a$, $a^\top\hat\Gamma_na=\frac1n\|T^\top a\|^2\ge0$. Para $|\hat\rho(h)|\le1$ se usa que los menores principales de una matriz definida no negativa son no negativos: el de índices $1$ y $h+1$ vale $\hat\gamma(0)^2-\hat\gamma(h)^2\ge0$. Para el divisor $n-h$ basta un contraejemplo: con $x=(1,0,-1)$ (media 0, $n=3$), las autocovarianzas con divisor $n-h$ son $\tilde\gamma(0)=\tfrac23$, $\tilde\gamma(1)=0$ y $\tilde\gamma(2)=-1$, y la matriz de Toeplitz resultante tiene el valor propio $\tfrac23-1=-\tfrac13<0$ (y el «coeficiente» $\tilde\rho(2)=-1{,}5$, imposible). Con el divisor $n$ salen $\tfrac23$, $0$, $-\tfrac13$ y los valores propios $\tfrac13$, $\tfrac23$ y $1$, todos positivos. $\blacksquare$

∎

*Diagrama: **Por qué dividir entre $n$.** Izquierda: con $n=20$ observaciones, el retardo $h$ dispone de $n-h$ pares; a $h=19$ queda uno solo. Derecha: el contraejemplo $x=(1,0,-1)$. Con divisor $n$ la matriz de Toeplitz tiene valores propios $1/3$, $2/3$ y $1$; con divisor $n-h$, uno vale $-1/3$ y $\tilde\rho(2)=-1{,}5$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-9))

El divisor $n$ introduce un sesgo (los $\hat\gamma(h)$ de retardos grandes se **encogen** hacia cero) a cambio de una matriz definida no negativa, necesaria para que los modelos ajustados con $\hat\gamma$ existan (capítulos 3 y 10). Además, con $h$ cerca de $n$ hay muy pocos productos: la regla de Box y Jenkins es tener unos 50 datos y **no interpretar retardos mayores que $n/4$**.

**¿Cuándo $\hat\rho(h)$ cae lejos de cero solo por azar?** Para ruido blanco, la distribución aproximada es normal con varianza $1/n$.

**Teorema 1.16** (bandas para el ruido blanco (Bartlett)). Si $\{Z_t\}\sim\mathrm{IID}(0,\sigma^2)$ y $H$ es fijo, entonces, cuando $n\to\infty$, el vector $\sqrt n\,(\hat\rho(1),\dots,\hat\rho(H))$ converge en distribución a $N(0,I_H)$: las autocorrelaciones muestrales son aproximadamente normales, independientes, con media 0 y varianza $1/n$.

*Idea.* Para ruido blanco, $\hat\gamma(h)\approx\frac1n\sum_tZ_{t+h}Z_t$. Cada sumando tiene media 0 y varianza $\sigma^4$, y los sumandos no están correlacionados, de modo que la suma tiene varianza $n\sigma^4$ y el promedio $\sigma^4/n$; al dividir entre $\hat\gamma(0)\approx\sigma^2$ queda $\operatorname{Var}\hat\rho(h)\approx1/n$. El teorema central del límite para sucesiones martingala-diferencia da la normalidad. De ahí las **bandas**: se rechaza que $\rho(h)=0$ a un nivel de 5 % cuando $|\hat\rho(h)|>1{,}96/\sqrt n$. Con $n=200$ la banda es $\pm0{,}1386$; con $n=240$ (la demanda), $\pm0{,}1265$.

**Observación 1.17** (la banda vale solo para ruido blanco). Si la serie **no** es ruido blanco, la varianza de $\hat\rho(h)$ es otra: la **fórmula de Bartlett** da $\operatorname{Var}\hat\rho(h)\approx\frac1n\sum_{k=1}^{\infty}\bigl[\rho(k+h)+\rho(k-h)-2\rho(h)\rho(k)\bigr]^2$, que con ruido blanco se reduce al término $k=h$ y vale $1/n$, pero puede ser mayor o menor que $1/n$: en un AR(1) con $\varphi>0$, $\hat\rho(1)$ varía menos; con autocorrelación positiva persistente, los retardos lejanos varían más. Por eso `statsmodels` dibuja por omisión bandas que se ensanchan con el retardo (`bartlett_confint=True`).

Un correlograma de 20 retardos son 20 contrastes a la vez: con nivel de 5 % se espera **uno** fuera de la banda aunque la serie sea ruido blanco (con los 200 valores del diagrama de la sección 5 sale el retardo 4). Una barra aislada en un retardo sin sentido no preocupa; muchas, o una en el retardo 12 de una serie mensual, sí.

> **Laboratorio interactivo: Mueve el retardo y mira el diagrama de dispersión de $X_t$ contra $X_{t-k}$ junto al valor de la autocorrelación**
>
> Eliges una serie del curso (o una simulada) y el retardo $k$. A la izquierda, un punto por cada par $(X_{t-k},X_t)$, azul si su producto de desviaciones es positivo y rojo si es negativo, con la recta de mínimos cuadrados. A la derecha, el correlograma con el retardo elegido en negro. ¿En qué retardos del correlograma de la demanda cambia el color dominante? ¿Qué pasa con la dispersión de la temperatura en $k=6$ y $k=12$? ¿Y con la del índice en niveles frente a la de sus rendimientos?
>
> Cada punto es un par (X_t−k, X_t). Las líneas de puntos son la media. Cuando casi todos los puntos caen en los cuadrantes de arriba a la derecha y de abajo a la izquierda (azules), la autocorrelación es positiva; si dominan los rojos, negativa. A la derecha, la barra negra es el retardo k.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-lab-2

Con la demanda, el programa del laboratorio da $\hat\rho(1)=0{,}972$, $\hat\rho(6)=0{,}794$ y $\hat\rho(12)=0{,}867$, y el correlograma completo es la figura siguiente.

*Diagrama: **El correlograma de la demanda en niveles.** Con 240 meses la banda es $\pm0{,}1265$ y los 36 retardos la superan. Decae despacio (de $0{,}972$ en el retardo 1 a $0{,}794$ en el 6) y ondula con periodo 12 (vuelve a subir a $0{,}867$ en el 12 y $0{,}735$ en el 24): el decaimiento lento es la marca de la tendencia y la ondulación, la de la estación.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-8))

Aquí la banda **no** significa lo que dice para el ruido blanco: la demanda en niveles no es estacionaria y $\hat\rho(h)$ estima algo que no existe. Lo útil es la **forma**: autocorrelaciones altas que decaen despacio y ondulan con el periodo de la estación son la firma de tendencia más estación. Las otras series lo cuentan a su manera: la temperatura tiene $\hat\rho(6)=-0{,}917$ y $\hat\rho(12)=0{,}889$, los pasajeros $\hat\rho(1)=0{,}948$ y $\hat\rho(12)=0{,}760$ (banda $\pm0{,}163$), y el índice en niveles $\hat\rho(1)=0{,}994$ frente a $-0{,}057$ en sus rendimientos.

> **Laboratorio interactivo: Empareja series y correlogramas: el laboratorio muestra cuatro series y cuatro autocorrelaciones revueltas; predice qué va con qué y compruébalo**
>
> Cuatro series de 120 valores (ruido blanco, un AR con coeficiente negativo, tendencia más ruido y una onda de periodo 12 más ruido) y sus cuatro correlogramas con letras y en otro orden. Elige la letra de cada serie y toca «Comprobar». ¿Qué rasgo del correlograma delata la estación? ¿Cuál delata un coeficiente negativo? Prueba con varias semillas y mira con cuáles te equivocas.
>
> Cuatro series (arriba, números) y cuatro autocorrelaciones muestrales (letras) revueltas. Antes de comprobar, di qué letra le toca a cada serie.
>
> Cada correlograma tiene sus bandas de ±1,96/√n (n = 120, ±0,179) y 30 retardos. Pistas para pensar: ¿decae rápido o lento? ¿cambia de signo? ¿se repite con algún periodo?
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-lab-3

### Práctica (en la terminal): Con `statsmodels.graphics.tsaplots.plot_acf` o `acf` en R, compara la autocorrelación muestral de 200 valores de ruido blanco con las bandas ±1,96/√n, y mira la de la demanda

Esta práctica **crea la carpeta de trabajo del curso**, `series`, con su entorno de Python, y baja los datos; los demás capítulos la reusan. Vas a calcular la autocorrelación de 200 valores de ruido blanco y la de la demanda de electricidad.

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

Si ya la tienes, solo entra a la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. En Python. Guarda este programa como `ruido_blanco.py` en la carpeta.

```
"""Autocorrelación de 200 valores de ruido blanco y de la demanda de electricidad, con las bandas de ±1,96/√n.
Uso: python ruido_blanco.py   (en la carpeta series, con el entorno activado; escribe ruido_blanco.png)"""
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.graphics.tsaplots import plot_acf
from statsmodels.tsa.stattools import acf

from series import demanda

rng = np.random.default_rng(2026)
z = rng.normal(size=200)
r = acf(z, nlags=20)
banda = 1.96 / np.sqrt(len(z))
fuera = [h for h in range(1, 21) if abs(r[h]) > banda]
print(f"ruido blanco, n = {len(z)}: banda ±{banda:.4f}")
print("retardos 1 a 20 fuera de la banda:", fuera, [float(round(r[h], 3)) for h in fuera])

y = demanda()
ry = acf(y, nlags=36)
bandy = 1.96 / np.sqrt(len(y))
print(f"\ndemanda, n = {len(y)}: banda ±{bandy:.4f}")
print("r1, r6, r12, r24:", [float(round(ry[h], 3)) for h in (1, 6, 12, 24)])
print("retardos 1 a 36 fuera de la banda:", int((np.abs(ry[1:]) > bandy).sum()), "de 36")

fig, ejes = plt.subplots(1, 3, figsize=(14, 4))
ejes[0].plot(z, lw=1, color="k")
ejes[0].set_title("200 valores de ruido blanco")
plot_acf(z, lags=20, ax=ejes[1], zero=False, bartlett_confint=False, title="Ruido blanco")
plot_acf(y, lags=36, ax=ejes[2], zero=False, bartlett_confint=False, title="Demanda de electricidad")
plt.tight_layout()
plt.savefig("ruido_blanco.png", dpi=120)
plt.show()
```

```
python ruido_blanco.py
```

2. En R. Guarda este guion como `ruido_blanco.R` y córrelo con `Rscript`, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador (solo usa `stats`, que ya viene).

```
# Autocorrelación de 200 valores de ruido blanco y de la demanda de electricidad
set.seed(2026)
z <- rnorm(200)
a <- acf(z, lag.max = 20, plot = FALSE)
banda <- 1.96 / sqrt(200)
cat("banda ±", round(banda, 4), "\n")
cat("retardos 1 a 20 fuera de la banda:", which(abs(a$acf[-1]) > banda), "\n")
d <- read.csv("https://aaramirez.github.io/mate-series-de-tiempo/datos/demanda.csv")
y <- ts(d$demanda, start = c(2005, 1), frequency = 12)
ay <- acf(y, lag.max = 36, plot = FALSE)
cat("r1, r6, r12, r24 de la demanda:", round(ay$acf[c(2, 7, 13, 25)], 3), "\n")
cat("retardos 1 a 36 fuera de la banda:", sum(abs(ay$acf[-1]) > 1.96 / sqrt(length(y))), "de 36\n")
png("ruido_blanco_R.png", width = 1100, height = 400)
par(mfrow = c(1, 3))
plot(z, type = "l", main = "200 valores de ruido blanco", ylab = "z")
acf(z, lag.max = 20, main = "Ruido blanco")
acf(y, lag.max = 36, main = "Demanda de electricidad")
dev.off()
```

```
Rscript ruido_blanco.R
```

**Qué observar:** que de los 20 retardos del ruido blanco de Python solo el **4** sale de la banda de $\pm0{,}1386$ (vale $-0{,}169$): uno de veinte, sin ninguna dependencia; que en R, con `set.seed(2026)` (R y NumPy generan otros números), ninguno sale, y con otras semillas la cuenta oscila alrededor de 1; que la demanda da $\hat\rho(1)=0{,}972$, $\hat\rho(6)=0{,}794$, $\hat\rho(12)=0{,}867$ y $\hat\rho(24)=0{,}735$, con **los 36 retardos fuera** de la banda de $\pm0{,}1265$ en los dos lenguajes, y un correlograma que decae despacio y ondula cada 12 meses. En `plot_acf` se pasó `bartlett_confint=False` para que la banda sea la constante $\pm1{,}96/\sqrt n$ de este capítulo.

## Ergodicidad: por qué una sola serie alcanza

> **Imagínalo así.** Para saber cuánto llueve en una ciudad se puede preguntar a mil ciudades parecidas **el mismo día** o seguir **una** ciudad durante mil días. Si la lluvia de un día influye poco en la de los días lejanos, las dos formas dan lo mismo. Si en esa ciudad hay una «sequía permanente» que no se olvida jamás, seguirla mil días solo cuenta cómo es esa ciudad, no cómo son las ciudades como ella.

La estadística con una sola serie pretende estimar $\mu$ con el promedio de **una** trayectoria, $\bar X_n=\frac1n\sum_{t=1}^nX_t$, cuando la definición de $\mu=E\,X_t$ es un promedio sobre **todas** las trayectorias. Que ese cambio sea legítimo es la **ergodicidad** (*ergodicity*): aquí, en su versión para la media.

**Definición 1.18** (ergodicidad en la media). Un proceso estacionario con media $\mu$ es **ergódico en la media** si $\bar X_n\to\mu$ en media cuadrática, es decir, $E(\bar X_n-\mu)^2\to0$.

El primer paso es una fórmula exacta para la varianza del promedio, que usa las autocovarianzas.

**Teorema 1.19** (el promedio y la autocovarianza). Sea $\{X_t\}$ estacionario con media $\mu$ y autocovarianza $\gamma$. Entonces

$$
\operatorname{Var}(\bar X_n)=\frac1n\sum_{|h|<n}\Bigl(1-\frac{|h|}n\Bigr)\gamma(h).\tag{1.4}
$$

Además: (a) si $\gamma(h)\to0$ cuando $h\to\infty$, entonces $\bar X_n\to\mu$ en media cuadrática (el proceso es ergódico en la media); (b) si $\sum_h|\gamma(h)|<\infty$, entonces $n\operatorname{Var}(\bar X_n)\to\sum_{h=-\infty}^\infty\gamma(h)$.

**Demostración · [Teorema 1.19](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#st01-teo-media).** La media de $\bar X_n$ es $\mu$, así que su error cuadrático es su varianza. Por bilinealidad, $\operatorname{Var}(\bar X_n)=\frac1{n^2}\sum_{s=1}^n\sum_{t=1}^n\gamma(s-t)$. Hay exactamente $n-|h|$ pares $(s,t)$ con $s-t=h$, de donde sale la fórmula [(1.4)](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#eq:st01-varmedia). (a) Como $0\le1-|h|/n\le1$ y $\gamma$ es par, $\operatorname{Var}(\bar X_n)\le\frac1n\sum_{|h|<n}|\gamma(h)|\le\frac2n\sum_{h=0}^{n-1}|\gamma(h)|$. Si $\gamma(h)\to0$, el promedio de Cesàro $\frac1n\sum_{h=0}^{n-1}|\gamma(h)|$ tiende a 0: dado $\varepsilon>0$ existe $N$ con $|\gamma(h)|<\varepsilon$ para $h\ge N$, y entonces el promedio es a lo más $\frac1n\sum_{h<N}|\gamma(h)|+\varepsilon$, que es menor que $2\varepsilon$ para $n$ grande. Luego $\operatorname{Var}(\bar X_n)\to0$. (b) $n\operatorname{Var}(\bar X_n)=\sum_{h\in\mathbb Z}(1-|h|/n)\mathbf 1_{\{|h|<n\}}\gamma(h)$; cada sumando está dominado por $|\gamma(h)|$, que es sumable, y converge a $\gamma(h)$; el teorema de convergencia dominada, aplicado a la suma, da el límite. $\blacksquare$

∎

La parte (b) tiene un resultado práctico: con dependencia que se apaga, $\operatorname{Var}\bar X_n\approx\frac1n\sum_h\gamma(h)$ y no $\gamma(0)/n$. Con autocorrelaciones **positivas** el promedio es **menos preciso** de lo que se cree; con negativas, más (ejercicio 7).

Falta mostrar que la ergodicidad **puede fallar** en un proceso perfectamente estacionario.

**Ejemplo 1.20** (un proceso estacionario que no es ergódico). Sea $A\sim N(0,\sigma_A^2)$ una variable aleatoria que se sortea **una vez** y $Z_t\sim\mathrm{IID}(0,\sigma^2)$ independiente de ella, y sea $X_t=A+Z_t$. Entonces $E\,X_t=0$ y $\gamma(h)=\sigma_A^2+\sigma^2\mathbf 1_{\{h=0\}}$: es estacionario. Pero $\gamma(h)\not\to0$, y por la fórmula [(1.4)](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#eq:st01-varmedia), $\operatorname{Var}\bar X_n=\sigma_A^2+\sigma^2/n\to\sigma_A^2>0$. En cada trayectoria $\bar X_n\to A$ (por la ley de los grandes números aplicada a los $Z_t$), no a $\mu=0$: **una trayectoria larga no revela la media del proceso**, sino la media de «su» $A$. En cambio, el promedio de $m$ trayectorias en un **mismo instante** sí se acerca a 0 cuando $m$ crece.

*Diagrama: **Ergódico y no ergódico.** Cuatro trayectorias de un AR(1) con coeficiente $0{,}7$ (izquierda) y de $X_t=A+Z_t$ (derecha), con la línea discontinua del promedio de cada trayectoria en el tiempo. A la izquierda todas apuntan a $0$, la media del proceso; a la derecha cada una apunta a su propio $A$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-diagrama-10))

> **Laboratorio interactivo: Un contraejemplo de ergodicidad: compara el promedio de una trayectoria larga con el de muchas trayectorias en un instante, y mira cómo fallan cuando la media del proceso es aleatoria**
>
> Primero predices qué pasa con $\sigma_A=2$ y $T=1\,000$, y luego lo revelas. Mueve $\sigma_A$ (con 0 es ruido blanco, ergódico), la longitud $T$ y el instante del corte $t_0$. ¿A partir de qué $\sigma_A$ deja de servir alargar la serie? ¿Qué vale la desviación de los promedios en el tiempo con $\sigma_A=0$ y $T=1\,000$ frente a $\sigma_A=1$?
>
> El proceso es X_t = A + Z_t, con A ~ N(0, σ_A²) sorteada una sola vez por trayectoria y Z_t ~ N(0, 1) independientes. Con σ_A = 0 es ruido blanco (ergódico). Con σ_A > 0 es estacionario (media 0, γ(h) = σ_A² para h ≠ 0) pero no ergódico. Izquierda: 5 trayectorias; línea discontinua, el promedio en el tiempo de cada una. Derecha: cómo se reparten esos promedios en 400 trayectorias.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#01-lab-4

La ergodicidad es el **puente** entre lo que piden las definiciones de $\mu$ y $\gamma(h)$ (promedios sobre las trayectorias) y lo que dan los datos (un promedio en el tiempo). Un proceso con $\gamma(h)\to0$ olvida su pasado: un tramo largo contiene muchas «muestras casi independientes», y por eso una sola serie alcanza. Hay un resultado más fuerte, el **teorema ergódico de Birkhoff** (ver «Para investigar»); basta la versión en media cuadrática, que el curso supone al estimar con una sola serie.

> **En la práctica.** **Dónde viven las series de tiempo.** En Python, una `pandas.Series` con índice de fechas y `statsmodels.tsa` (`acf`, `plot_acf` y los modelos de los capítulos siguientes); en R, la clase `ts`, `acf`, `arima` y los paquetes `forecast` y `fable`. Las series reales se consiguen en bases públicas como **FRED** (*Federal Reserve Economic Data*, la base de la Reserva Federal de San Luis) y en los institutos de estadística. La misma estructura aparece en el **pronóstico de la demanda de electricidad** de los operadores de los sistemas eléctricos, en el de **tráfico de una red de telecomunicaciones**, en el de **llamadas a un centro de contacto** y en el de **ventas e inventarios**. En todos el primer paso es el de este capítulo: graficar y mirar el correlograma. Precaución: la banda de $\pm1{,}96/\sqrt n$ es solo para ruido blanco.

## Ejercicios

**Ejercicio 1.1** ★☆☆. Calcula a mano $\hat\gamma(0)$, $\hat\gamma(1)$, $\hat\gamma(2)$, $\hat\rho(1)$ y $\hat\rho(2)$ de la serie $x=(2,6,5,8,4)$.

**Pista.** La media es 5; usa el divisor $n=5$ en todos los retardos.

**Solución.** Con $y=(-3,1,0,3,-1)$: $\hat\gamma(0)=20/5=4$; $\hat\gamma(1)=(-3+0+0-3)/5=-1{,}2$; $\hat\gamma(2)=(0+3+0)/5=0{,}6$. Entonces $\hat\rho(1)=-0{,}3$ y $\hat\rho(2)=0{,}15$.

**Ejercicio 1.2** ★☆☆. Di si son estacionarios en sentido amplio ($Z_t\sim\mathrm{RB}(0,\sigma^2)$): (a) $X_t=Z_t+Z_{t-1}$; (b) $X_t=3+Z_t$ si $t$ es par y $X_t=5+Z_t$ si es impar; (c) $X_t=t\,Z_t$. Si lo son, halla $\gamma(h)$.

**Pista.** Mira primero si la media depende de $t$, y después la varianza.

**Solución.** (a) Sí: $\mu=0$, $\gamma(0)=2\sigma^2$, $\gamma(\pm1)=\sigma^2$ y $\gamma(h)=0$ si $|h|\ge2$. (b) No: la media alterna entre 3 y 5. (c) No: $\operatorname{Var}X_t=t^2\sigma^2$ cambia con $t$.

**Ejercicio 1.3** ★★☆. Sean $A$ y $B$ no correlacionadas con media 0 y varianza $\sigma^2$, y $X_t=A\cos\omega t+B\sin\omega t$. Demuestra que es estacionario con $\gamma(h)=\sigma^2\cos\omega h$. ¿Es ergódico en la media si $\omega\notin\{0,\pi\}$?

**Pista.** Usa $\cos\alpha\cos\beta+\sin\alpha\sin\beta=\cos(\alpha-\beta)$. Para el promedio, suma una progresión geométrica.

**Solución.** $E\,X_t=0$ y $\operatorname{Cov}(X_{t+h},X_t)=\sigma^2[\cos\omega(t+h)\cos\omega t+\sin\omega(t+h)\sin\omega t]=\sigma^2\cos\omega h$ (los términos con $AB$ se anulan): no depende de $t$. Como $\gamma(h)\not\to0$, el teorema de la sección 7 no se aplica, pero $\bar X_n$ es una combinación de sumas $\sum\cos\omega t$ y $\sum\sin\omega t$ **acotadas** dividida entre $n$, así que tiende a 0 y el proceso **sí** es ergódico en la media: $\gamma(h)\to0$ es suficiente, no necesaria.

**Ejercicio 1.4** ★★☆. Para $X_t=Z_t+\theta Z_{t-1}$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$ halla $\gamma(h)$ y $\rho(1)$, y demuestra que $|\rho(1)|\le\tfrac12$. ¿Para qué $\theta$ se alcanza?

**Pista.** $\rho(1)=\theta/(1+\theta^2)$. Usa $(1\pm\theta)^2\ge0$.

**Solución.** $\gamma(0)=\sigma^2(1+\theta^2)$, $\gamma(\pm1)=\sigma^2\theta$ y $\gamma(h)=0$ si $|h|\ge2$. De $(1-\theta)^2\ge0$ sale $2\theta\le1+\theta^2$ y de $(1+\theta)^2\ge0$, $-2\theta\le1+\theta^2$; luego $|\rho(1)|\le\tfrac12$, con igualdad en $\theta=\pm1$.

**Ejercicio 1.5** ★★☆. Con `series.py`, calcula $\hat\rho(1)$ y $\hat\rho(12)$ de la demanda y de la temperatura, la banda $1{,}96/\sqrt n$ y cuántos de los primeros 24 retardos de la demanda salen de ella. ¿Qué significa que salgan todos?

**Pista**

`acf(y, nlags=24)` de `statsmodels.tsa.stattools`; con $n=240$ la banda vale $0{,}1265$.

**Solución.** Demanda: $\hat\rho(1)=0{,}972$ y $\hat\rho(12)=0{,}867$; temperatura: $0{,}843$ y $0{,}889$. Los 24 retardos de la demanda superan la banda, pero eso no mide dependencia «verdadera»: la serie no es estacionaria (tiene tendencia y estación), $\hat\rho$ mide sobre todo el parecido de la tendencia consigo misma y la banda del ruido blanco no tiene sentido. La señal es la forma: decae despacio y ondula cada 12 meses.

**Ejercicio 1.6** ★★★. Sean $\{X_t\}$ y $\{Y_t\}$ estacionarios, de media 0 e independientes, con autocovarianzas $\gamma_X$ y $\gamma_Y$. Demuestra que $\gamma_X+\gamma_Y$ y $\gamma_X\gamma_Y$ son autocovarianzas, y por tanto pares y definidas no negativas.

**Pista.** Considera $X_t+Y_t$ y $X_tY_t$, y usa la independencia para factorizar esperanzas.

**Solución.** $\operatorname{Cov}(X_{t+h}+Y_{t+h},X_t+Y_t)=\gamma_X(h)+\gamma_Y(h)$ y la media es 0. Para el producto, $E[X_tY_t]=0$ y $E[X_{t+h}Y_{t+h}X_tY_t]=E[X_{t+h}X_t]\,E[Y_{t+h}Y_t]=\gamma_X(h)\gamma_Y(h)$, que no depende de $t$ y es finita. Por [Teorema 1.9](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#st01-teo-acv) ambas son pares y definidas no negativas.

**Ejercicio 1.7** ★★★. Para $X_t=Z_t+\theta Z_{t-1}$, demuestra que $n\operatorname{Var}\bar X_n=\sigma^2[(1+\theta^2)+2\theta(1-1/n)]$ y que su límite es $\sigma^2(1+\theta)^2$. Compáralo con $\gamma(0)$ para $\theta=0{,}8$, $\theta=0$ y $\theta=-1$.

**Pista.** Usa [(1.4)](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html#eq:st01-varmedia): solo sobreviven $h=0,\pm1$.

**Solución.** $n\operatorname{Var}\bar X_n=\gamma(0)+2(1-1/n)\gamma(1)$, y el límite es $\sigma^2(1+\theta)^2$. Con $\theta=0{,}8$ vale $3{,}24\sigma^2$ contra $\gamma(0)=1{,}64\sigma^2$: casi el **doble** de varianza que con datos independientes. Con $\theta=0$ coinciden. Con $\theta=-1$ el límite es 0: la suma $\sum(Z_t-Z_{t-1})$ es telescópica.

**Ejercicio 1.8** ★★☆. En $X_t=A+Z_t$ con $A\sim N(0,\sigma_A^2)$ y $Z_t\sim\mathrm{IID}(0,\sigma^2)$, calcula $\operatorname{Var}\bar X_n$ y la probabilidad aproximada de que $|\bar X_n|>1$ con $\sigma_A=2$, $\sigma=1$ y $n=1\,000$. ¿Y con $\sigma_A=0$?

**Pista.** $\bar X_n=A+\bar Z_n$ es normal con media 0; estandariza.

**Solución.** $\operatorname{Var}\bar X_n=\sigma_A^2+\sigma^2/n=4{,}001$, desviación $2{,}0$, y $P(|\bar X_n|>1)\approx2[1-\Phi(0{,}5)]\approx0{,}617$: más de la mitad de las trayectorias largas se aleja de la media en más de 1. Con $\sigma_A=0$ la desviación es $1/\sqrt{1\,000}=0{,}032$ y la probabilidad es prácticamente 0.

## Con la IA

### Prompt para la IA: Lee mi correlograma

```
Te paso la lista de mis autocorrelaciones muestrales de los retardos 1 a 24, el número de observaciones y la frecuencia de mi serie (mensual, diaria…). Dime, en orden: cuál es la banda de ±1,96/√n y cuántos retardos la superan; cuántos esperarías fuera por puro azar; si el patrón (decaimiento lento, ondulación con algún periodo, un corte brusco) sugiere tendencia, estación o dependencia de corto plazo; y por qué la banda no vale si la serie no es estacionaria. Después propón qué gráfica o transformación probarías antes de modelar.
```

## La idea clave

Una serie de tiempo es **una sola trayectoria** de un proceso estocástico, y lo que se estima de ella solo tiene sentido si el mecanismo no cambia con el tiempo: la **estacionariedad** (aquí, en sentido amplio: media constante y covarianza que depende solo del retardo). La dependencia queda en la **autocovarianza** $\gamma(h)$, siempre par y definida no negativa, y toda función así lo es de algún proceso. El ruido blanco es la serie sin dependencia; los estimadores muestrales ($\hat\gamma$ con divisor $n$) traen una banda de $\pm1{,}96/\sqrt n$ que deja fuera 1 retardo de 20 por azar. La demanda ($\hat\rho(1)=0{,}972$, $\hat\rho(12)=0{,}867$) no es estacionaria: su correlograma delata tendencia y estación. Y que una serie alcance para estimar la media depende de la **ergodicidad**: con $\gamma(h)\to0$ sí; con una media aleatoria, como $X_t=A+Z_t$, no.

*La estacionariedad permite promediar en el tiempo lo que no se puede promediar entre trayectorias.*

## Pruébate

### Pruébate

- **¿Qué diferencia hay entre un proceso y una serie de tiempo?**
  Respuesta: El proceso es el mecanismo, con todas sus trayectorias posibles; la serie es un tramo de una sola, la que se observó.
- **¿Por qué la estacionariedad en sentido amplio no implica la estricta?**
  Respuesta: Porque solo fija los dos primeros momentos: la distribución puede cambiar con $t$ (normal en los instantes pares, exponencial desplazada en los impares) sin tocar la media ni la covarianza.
- **¿Por qué una función par y acotada por $\gamma(0)$ no basta para ser autocovarianza?**
  Respuesta: Porque falta que $\Gamma_n$ tenga valores propios no negativos: con $\gamma(0)=1$ y $\gamma(\pm1)=0{,}8$ hay uno negativo y saldría una varianza negativa.
- **¿Por qué se divide entre $n$ y no entre $n-h$ al estimar $\gamma(h)$?**
  Respuesta: Porque con $n$ la matriz $\hat\Gamma_n$ es definida no negativa y $|\hat\rho(h)|\le1$; con $n-h$ no ($x=(1,0,-1)$ da $\tilde\rho(2)=-1{,}5$).
- **De 20 retardos de un ruido blanco, ¿cuántos esperas fuera de la banda?**
  Respuesta: Uno: la banda es el intervalo del 95 % de cada retardo y $20\times0{,}05=1$.
- **¿Por qué el promedio de una trayectoria no estima la media en $X_t=A+Z_t$?**
  Respuesta: Porque $A$ no se olvida: $\gamma(h)\not\to0$ y el promedio converge a $A$, que cambia de una trayectoria a otra.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué enuncia el teorema ergódico de Birkhoff y en qué se diferencia de la ley de los grandes números en media cuadrática de este capítulo?
   Pista: busca «Birkhoff ergodic theorem stationary process time average».
2. ¿Qué es la corrección de Bonferroni y por qué importaría al leer los 20 retardos de un correlograma como 20 contrastes?
   Pista: busca «Bonferroni correction multiple comparisons».
3. ¿Cómo se simula una serie gaussiana con una autocovarianza dada cuando se conoce $\gamma(h)$?
   Pista: busca «simulate stationary Gaussian process Cholesky Toeplitz».
4. ¿Qué es un proceso cicloestacionario y en qué se diferencia de uno estacionario?
   Pista: busca «cyclostationary process periodically correlated».

## Para saber más

### Para saber más

- [fpp3, el paquete de R](https://cran.r-project.org/package=fpp3) · publicado en CRAN (Comprehensive R Archive Network, el repositorio de paquetes de R), acompaña a Forecasting: Principles and Practice (Hyndman y Athanasopoulos), libro libre en línea (el repositorio github.com/robjhyndman/fpp3 enlaza su versión web), con sus capítulos de estacionariedad y autocorrelación
- [statsmodels, acf](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.acf.html) · la función de la práctica, con el parámetro adjusted
- [statsmodels, plot_acf](https://www.statsmodels.org/stable/generated/statsmodels.graphics.tsaplots.plot_acf.html) · el correlograma con bandas y la opción bartlett_confint
- [R, stats::acf](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/acf.html) · la ACF en R, con sus bandas de ±1,96/√n
- [Ergodicity](https://en.wikipedia.org/wiki/Ergodicity) · la idea general de ergodicidad y sus teoremas, en inglés

---

# Estimación y supresión de la tendencia y la estacionalidad

*La demanda de electricidad de veinte años es la suma de tres cosas que se pueden separar: una **tendencia** que sube unos $3{,}2\,\%$ al año, una **estación** que en julio y agosto la lleva a $10\,\%$ sobre la tendencia y en abril a $5\,\%$ por debajo, y un **resto** de desviación típica $0{,}0105$ en logaritmos, frente a $0{,}2023$ de la serie entera. Este capítulo muestra las dos maneras de limpiar una serie antes de modelarla: **estimar** la tendencia y la estación y restarlas (el modelo clásico, las medias móviles, los promedios por mes y el método STL) o **quitarlas con diferencias** sin estimar nada. Se demuestra que $\nabla^k$ vuelve constante a un polinomio de grado $k$, que $\nabla_s$ anula toda estación de periodo $s$, que una media móvil simétrica deja pasar las rectas y que la $2\times12$ elimina una estación fija de periodo 12. Y se ve por qué la estación de la demanda es multiplicativa: la amplitud pasa de 548 GWh en 2005 a 1 099 en 2024, pero en porcentaje del nivel casi no cambia.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) la demanda mensual de electricidad del país (240 meses, de enero de 2005 a diciembre de 2024, en GWh; el país y sus cifras son ficticios) mostró una autocorrelación que decae despacio y ondula: $\hat\rho(1)=0{,}972$ y $\hat\rho(12)=0{,}867$. Es lo que le hacen a una serie una **tendencia** y una **estación**: no es estacionaria, y los modelos de los caps. 4 a 6 describen procesos estacionarios. Hay dos caminos. El primero es **estimar** la tendencia y la estación, restarlas y modelar lo que queda. El segundo es **quitarlas con diferencias**, sin estimar nada. Este capítulo es dueño de los dos, de los operadores $B$ y $\nabla$ y del método **STL** (*seasonal-trend decomposition using loess*, descomposición estacional y de tendencia con regresión local). Cuándo diferenciar es la decisión correcta (y cuándo se pasa uno) es de los [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) y [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html); las estaciones dentro de un modelo, que aquí solo se quitan, son del [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html).

*Diagrama: **El análisis de una serie, de punta a punta.** Se grafica la demanda, se transforma (el logaritmo, porque la estación crece con el nivel), se quitan la tendencia y la estación (restándolas o con $\nabla\nabla_{12}$), se modela el resto como proceso estacionario y se pronostica deshaciendo los pasos. Este capítulo es el tercer cuadro; la flecha de vuelta dice que, si el resto todavía tiene tendencia o estación, se vuelve a limpiar. A la derecha, lo que cada paso hace con la demanda.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-1))

## El modelo clásico de descomposición: aditivo y multiplicativo

> **Imagínalo así.** El caudal de un río: su nivel medio de un año a otro sube o baja despacio (la tendencia), cada año las lluvias lo llenan y lo vacían en las mismas semanas (la estación) y las tormentas sueltas son el resto. Para estudiar las tormentas hay que descontar primero lo que el río hace todos los años.

El **modelo de descomposición clásica** (*classical decomposition model*) supone que lo que se observa es la suma de tres piezas.

**Definición 2.1** (descomposición clásica aditiva). Una serie $x_1,\dots,x_n$ sigue el modelo clásico si es una realización de

$$
X_t=m_t+s_t+Y_t,\qquad t=1,\dots,n,\tag{2.1}
$$

donde $m_t$ es la **tendencia** (*trend*), una función lenta del tiempo; $s_t$ es la **componente estacional** (*seasonal component*), con $s_{t+d}=s_t$ y $\sum_{j=1}^{d}s_j=0$, siendo $d$ el periodo ($d=12$ en datos mensuales); e $Y_t$ es el **resto** (*remainder*, *irregular*), un proceso estacionario con $E\,Y_t=0$.

La condición $\sum_{j=1}^ds_j=0$ no es un adorno: sin ella el modelo no está determinado, porque a $s_t$ se le puede sumar cualquier constante $c$ y restársela a $m_t$ sin cambiar $X_t$. Con la condición, todo el nivel medio vive en la tendencia y la estación solo reparte el año en meses altos y bajos.

Si se estiman $\hat m_t$ y $\hat s_t$, el resto estimado $\hat y_t=x_t-\hat m_t-\hat s_t$ es lo que se modela con los procesos de los caps. 4 y 5. En la demanda es pequeño: $0{,}2023$ es la desviación típica del logaritmo de la serie y $0{,}0105$ la del resto de STL (sección 6).

**¿Aditivo o multiplicativo?** En el modelo [(2.1)](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#eq:st02-clasico) la estación suma lo mismo sin importar el nivel. La demanda no se comporta así. Dentro de cada año, la diferencia entre el mes más alto y el más bajo fue de $548$ GWh en 2005, $836$ en 2014 y $1\,099$ en 2024: la amplitud casi se duplicó porque el nivel casi se duplicó ($1{,}82$ veces). Medida contra la demanda media de su año ($3\,653$, $4\,826$ y $6\,663$ GWh), la amplitud es casi la misma: $15{,}0\,\%$, $17{,}3\,\%$ y $16{,}5\,\%$. Julio de 2005 fue de $3\,970$ GWh y julio de 2024, de $7\,298$: es $1{,}84$ veces el primero, igual que la tendencia. Eso es una estación **multiplicativa**:

$$
X_t=m_t\,s_t\,Y_t,\qquad\text{o}\qquad \log X_t=\log m_t+\log s_t+\log Y_t .\tag{2.2}
$$

Al tomar logaritmos el producto se vuelve suma, y todo lo del modelo aditivo vale para el logaritmo. Por eso es costumbre descomponer el logaritmo cuando la amplitud crece con el nivel; en el logaritmo la amplitud dentro del año es casi constante: $0{,}147$, $0{,}170$ y $0{,}163$ en esos tres años. (Cuál transformación usar en general es del [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html), con Box y Cox.) Los programas que descomponen «multiplicativamente» normalizan los índices a promedio aritmético 1 y no geométrico; la diferencia es de segundo orden.

*Diagrama: **La estación de la demanda crece con el nivel.** A la izquierda, el año de 2005, el de 2014 y el de 2024 en GWh, mes por mes: la forma es la misma, pero las curvas se estiran. A la derecha, las mismas tres curvas como porcentaje de la media de su año: se encima casi del todo. Esa es la señal de una estación multiplicativa.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-2))

## Estimar la tendencia: ajuste polinomial y medias móviles

> **Imagínalo así.** Para saber hacia dónde sube una ladera no se mira cada piedra: se mira de lejos. Cuanto más lejos, más suave se ve la ladera, pero también se pierden las lomas pequeñas que sí estaban allí. El ancho de una media móvil es qué tan lejos se mira.

**Ajuste polinomial.** La forma más directa de estimar la tendencia es suponer $m_t=a_0+a_1t+\cdots+a_kt^k$ y hallar los $a_j$ por mínimos cuadrados, que es una regresión como la del curso de [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html). Sobre el logaritmo de la demanda, una recta tiene pendiente $0{,}00279$ por mes, que son $3{,}4\,\%$ al año (recta sobre los veinte años; el promedio de las diferencias anuales da $3{,}21\,\%$: de ahí el «unos $3{,}2\,\%$» inicial). Pero un polinomio es una camisa de fuerza: subir el grado apenas mejora (desviación típica de lo que queda: $0{,}0589$ con grado 1, $0{,}0588$ con 2 y $0{,}0580$ con 3, casi todo estación), se dispara fuera del rango de los datos y supone una tendencia que no cambia de ritmo.

**Medias móviles.** La alternativa es estimar la tendencia en cada instante con los datos de alrededor.

**Definición 2.2** (media móvil centrada). Una **media móvil** (*moving average*) de $2q+1$ términos estima la tendencia en $t$ promediando los $2q+1$ valores centrados en $t$:

$$
\hat m_t=\frac1{2q+1}\sum_{j=-q}^{q}X_{t+j},\qquad q+1\le t\le n-q .\tag{2.3}
$$

En general, un **filtro** (*filter*) de pesos $a_j$, $j=-q,\dots,q$, produce $\sum_ja_jX_{t+j}$ y es **simétrico** si $a_{-j}=a_j$ y $\sum_ja_j=1$.

Dos cosas se piden a un filtro que estima la tendencia: que no la deforme y que aplane el ruido. La primera es una propiedad exacta de los filtros simétricos.

**Proposición 2.3** (un filtro simétrico no deforma una recta). Si $a_{-j}=a_j$ y $\sum_ja_j=1$, y $m_t=\alpha+\beta t$ es una recta, entonces $\sum_{j=-q}^qa_j\,m_{t+j}=m_t$ para todo $t$.

**Demostración · [Proposición 2.3](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-prop-recta).** Se abre la suma: $\sum_ja_j\bigl(\alpha+\beta(t+j)\bigr)=(\alpha+\beta t)\sum_ja_j+\beta\sum_jj\,a_j$. El primer sumando es $\alpha+\beta t$ porque $\sum_ja_j=1$. El segundo es cero: al ser $a_{-j}=a_j$, cada término $j\,a_j$ se cancela con el de $-j$, que vale $-j\,a_j$, y el de $j=0$ es nulo. $\blacksquare$

∎

Con una curva sí deforma. Para una parábola $m_t=ct^2$, la media de $2q+1$ términos da $\frac1{2q+1}\sum_j c(t+j)^2=ct^2+c\,\frac{q(q+1)}3$ (porque $\sum_{j=-q}^qj^2=\frac{q(q+1)(2q+1)}3$): un **sesgo** que crece con el ancho. En cambio, si lo que hay encima de la tendencia es ruido blanco de varianza $\sigma^2$, el promedio tiene varianza $\sigma^2\sum_ja_j^2=\sigma^2/(2q+1)$: un **ruido** que baja con el ancho. Ese es el dilema de toda estimación de la tendencia.

> **Laboratorio interactivo: La demanda eléctrica descompuesta: mueve el ancho de la media móvil y mira cómo se reparte la serie entre tendencia y resto**
>
> Eliges el ancho de una media móvil centrada, de 3 a 61 meses, sobre el logaritmo de la demanda o sobre los GWh. Un ancho impar es la media simple de la fórmula [(2.3)](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#eq:st02-mm); un ancho par $m$ es la media $2\times m$, con los extremos a medio peso. Arriba se ven la serie y su tendencia estimada; en medio, el resto $x_t-\hat m_t$ (con el choque de 2020 marcado); abajo, la autocorrelación del resto con sus bandas. ¿Qué ancho deja la tendencia más lisa? ¿Qué pasa con la estación cuando el ancho es 12, 24 o 36, y qué cuando es 3 o 5? ¿Cuántos meses se pierden en cada extremo?
>
> Arriba, la serie (color del texto) y su tendencia estimada; en medio, el resto (la serie menos la tendencia) con abril a junio de 2020 sombreado; abajo, su autocorrelación. Un ancho par m es la media 2×m, con los extremos a medio peso: con m = 12 es la 2×12 de la sección 3. La tendencia solo existe donde cabe la ventana: se pierden m/2 meses en cada extremo si m es par y (m − 1)/2 si es impar.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-lab-1

Sobre el logaritmo de la demanda, con ancho 3 el resto es pequeño (desviación típica $0{,}0124$) pero eso es una trampa: la «tendencia» de tres meses sigue a la estación, y el resto ya no tiene nada que modelar ni nada que decir. Con ancho 12 la tendencia es lisa y el resto ($0{,}0573$) lleva la estación entera, que es lo que se quiere separar en el paso siguiente. El caso 12 se escribe $2\times12$ y tiene su razón, que se demuestra en la sección siguiente. Dos precios: se pierden $q$ valores en cada extremo (con $2\times12$, seis: no hay tendencia de julio a diciembre de 2024, justo donde más se la necesita) y un choque como el de abril a junio de 2020 tira de la tendencia a su alrededor.

*Diagrama: **Dos maneras de estimar la tendencia de la demanda.** La serie (en gris), la tendencia que da una recta ajustada al logaritmo (grado 1) y una cúbica (grado 3), y la que da la media móvil $2\times12$. Las curvas polinomiales pasan por el centro de la nube y no siguen los cambios de ritmo; la media móvil los sigue, y deja de existir seis meses antes de cada extremo.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-5))

## Estimar la estacionalidad: promedios por estación

> **Imagínalo así.** Para saber cuánto más caro es diciembre en una tienda no sirve un solo diciembre: se promedian todos, después de descontar lo que la tienda ya había crecido. Los diciembres sueltos traen su propio ruido; el promedio de veinte lo cancela casi todo.

El método clásico estima la estación en cinco pasos, con $d=12$ y $n$ múltiplo de 12 para que cada mes aparezca el mismo número de veces.

1. **Tendencia.** Se estima $\hat m_t$ con una media móvil que anule la estación, la $2\times12$ de abajo.
2. **Desviaciones.** Se resta $x_t-\hat m_t$ (o, en el modelo multiplicativo, se divide $x_t/\hat m_t$).
3. **Promedios por mes.** Para cada mes $k=1,\dots,12$, $w_k$ es el promedio de las desviaciones de ese mes en todos los años disponibles.
4. **Centrar.** $\hat s_k=w_k-\frac1{12}\sum_{i=1}^{12}w_i$ (o, en el multiplicativo, se divide entre el promedio de los $w_k$), para que cumpla $\sum\hat s_k=0$ (o promedio 1), y se repite cada año: $\hat s_{t+12}=\hat s_t$.
5. **Resto.** $\hat y_t=x_t-\hat m_t-\hat s_t$ (o $x_t/(\hat m_t\hat s_t)$), y la serie **desestacionalizada** (*seasonally adjusted*) es $x_t-\hat s_t$ (o $x_t/\hat s_t$).

*Diagrama: **La descomposición clásica multiplicativa, paso a paso.** Para julio de 2019: la demanda fue de $6\,297$ GWh y la tendencia $2\times12$, de $5\,713$; el cociente fue $1{,}1022$. Promediado con los demás julios y centrado, el índice de julio es $1{,}1032$, y lo que queda ($0{,}9991$) es el resto de ese mes. A la derecha, los doce índices.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-3))

El filtro del primer paso debe borrar la estación del todo. Para datos mensuales, la media móvil **$2\times12$** es el promedio de dos medias móviles de 12 meses desplazadas un mes (por eso su nombre) y tiene 13 pesos: $\frac1{24}$ en los extremos y $\frac1{12}$ en los once del centro.

**Proposición 2.4** (la media móvil 2×12 elimina una estación fija de periodo 12). Sean los pesos $a_{\pm6}=\frac1{24}$ y $a_j=\frac1{12}$ para $|j|\le5$. Si $s_{t+12}=s_t$ y $\sum_{j=1}^{12}s_j=0$, entonces $\sum_{j=-6}^6a_j\,s_{t+j}=0$ para todo $t$. Además $\sum_ja_j=1$ y $a_{-j}=a_j$, de modo que, por la proposición [Proposición 2.3](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-prop-recta), el filtro deja intacta una tendencia lineal.

**Demostración · [Proposición 2.4](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-prop-2x12).** Por la periodicidad, $s_{t-6}=s_{t+6}$, así que $\frac1{24}s_{t-6}+\frac1{24}s_{t+6}=\frac1{12}s_{t+6}$. Entonces la suma es $\frac1{12}\bigl(s_{t-5}+s_{t-4}+\cdots+s_{t+5}+s_{t+6}\bigr)$: doce valores consecutivos de la estación. Cualquier ventana de 12 valores consecutivos de una función de periodo 12 contiene cada mes del año exactamente una vez, y su suma es $\sum_{j=1}^{12}s_j=0$. Los pesos suman $11\cdot\frac1{12}+2\cdot\frac1{24}=1$ y son simétricos por construcción. $\blacksquare$

∎

La media simple de 13 términos, en cambio, suma doce valores y uno más, $s_{t+6}$, y entrega $s_{t+6}/13$ en lugar de $0$: con una estación de $10\,\%$, cerca de $0{,}8\,\%$ de ondulación en una tendencia que se quería lisa.

*Diagrama: **Los pesos de la media móvil $2\times12$ y su efecto sobre una estación.** Arriba, los 13 pesos: $\frac1{24}$ en los extremos y $\frac1{12}$ en el centro. Abajo, una estación de periodo 12 con la forma de la demanda: la salida de la $2\times12$ es cero en todos los meses (la estación desaparece), y la de la media simple de 13 términos sigue ondulando.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-4))

**Con la demanda.** Con los pasos anteriores sobre los GWh, el multiplicativo da los doce índices $0{,}9567$; $0{,}9549$; $0{,}9576$; $0{,}9448$; $0{,}9854$; $1{,}0486$; $1{,}1032$; $1{,}0983$; $1{,}0527$; $0{,}9938$; $0{,}9543$; $0{,}9498$ (de enero a diciembre). Quiere decir: en julio la demanda es $10{,}3\,\%$ mayor que la tendencia y en abril $5{,}5\,\%$ menor. Los más altos son julio y agosto (el aire acondicionado). El método aditivo da, en GWh, $+507{,}5$ en julio y $-274{,}4$ en abril, el mismo número de GWh en 2005 que en 2024. Eso es el defecto del aditivo: $507{,}5$ GWh son $13{,}9\,\%$ de la tendencia de mediados de 2005 ($3\,657$ GWh) y solo $7{,}6\,\%$ de la de mediados de 2024 ($6\,661$).

**Desestacionalizar** es dividir por el índice, y es lo que hace útil la serie: de junio a julio de 2024 la demanda cruda subió $5{,}9\,\%$ ($6\,889$ a $7\,298$ GWh); la serie desestacionalizada, de $6\,570$ a $6\,615$, subió $0{,}7\,\%$. El aumento de julio era la estación y no una novedad.

La prueba de si la descomposición «se llevó» la estructura es mirar el resto. El del modelo **aditivo** conserva una autocorrelación de $0{,}385$ en el retardo 12: su dispersión crece con el nivel y la estación que dejó mal descontada reaparece cada año. El del modelo **multiplicativo** (el logaritmo del cociente) baja a $0{,}106$, apenas fuera de la banda $\pm0{,}1265$. La aditiva supone una estación fija en GWh; la multiplicativa, una proporción, que es lo que la demanda hace. El choque de 2020 cae en el resto: en abril de 2020 el cociente es $0{,}9362$ ($6{,}4\,\%$ debajo de lo esperable) y el resto aditivo, $-398$ GWh.

> **Laboratorio interactivo: Aditivo contra multiplicativo: haz que la amplitud estacional crezca con el nivel y mira cuál descomposición deja un resto limpio y qué hace el logaritmo**
>
> Con la demanda real o con una serie simulada (semilla 2026) cuya tendencia crece a la tasa que elijas y cuya estación es aditiva (los mismos GWh cada año) o multiplicativa (una proporción del nivel), se aplican la descomposición clásica aditiva, la multiplicativa y la aditiva sobre el logaritmo. Antes de revelar, predices cuál deja el resto más limpio; después se muestran los dos restos, en porcentaje del nivel, y su autocorrelación en el retardo 12. ¿Qué pasa con $g=0\,\%$? ¿Y con una estación multiplicativa y $g=6\,\%$? ¿Por qué la aditiva sobre el logaritmo da el mismo resto que la multiplicativa?
>
> Los dos restos se miden en porcentaje de la tendencia y con la misma escala, para poder compararlos. En la serie simulada la tendencia crece g % al año desde 3 500 GWh, la estación tiene la forma de la demanda (los doce índices de la sección 3 reescalados a la amplitud elegida) y el ruido es σ %; la semilla se muestra en la lectura. La tercera descomposición del texto, la aditiva sobre el logaritmo, aparece solo en la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-lab-4

## El operador de diferencias y el operador de retardo

> **Imagínalo así.** Una cinta de casillas, una por mes, con la demanda escrita en cada una. El **retardo** es correr la cinta una casilla hacia atrás para que en cada casilla aparezca el dato del mes anterior. La **diferencia** es lo que se ve al restar lo que está en la casilla de lo que acaba de llegar de la de al lado: cuánto cambió.

En lugar de estimar $m_t$ y $s_t$, se pueden eliminar. Para eso conviene un lenguaje compacto, el de los operadores.

**Definición 2.5** (retardo y diferencias). El **operador de retardo** (*backshift operator*) $B$ actúa sobre una serie así: $BX_t=X_{t-1}$, y por tanto $B^kX_t=X_{t-k}$. El **operador de diferencias** (*difference operator*) es $\nabla=1-B$, esto es, $\nabla X_t=X_t-X_{t-1}$; el de **diferencias estacionales** (*seasonal difference*) de periodo $s$ es $\nabla_s=1-B^s$, esto es, $\nabla_sX_t=X_t-X_{t-s}$. Las potencias son composiciones: $\nabla^2X_t=\nabla(\nabla X_t)=X_t-2X_{t-1}+X_{t-2}$.

Como $B$ solo desplaza, un polinomio en $B$ se multiplica como un polinomio ordinario en una variable: $B^iB^j=B^{i+j}$ y $(1-B)(1+B)=1-B^2$. De esa observación salen todas las reglas de uso.

- **Conmutan.** Aplicar $\nabla$ y después $\nabla_{12}$ es lo mismo que aplicar $\nabla_{12}$ y después $\nabla$, porque $(1-B)(1-B^{12})=(1-B^{12})(1-B)$. Se obtiene $\nabla\nabla_{12}X_t=X_t-X_{t-1}-X_{t-12}+X_{t-13}$.
- **$\nabla_s$ contiene a $\nabla$.** Como $1-B^s=(1-B)(1+B+\cdots+B^{s-1})$, $\nabla_{12}=\nabla\,(1+B+\cdots+B^{11})$: hace, de paso, una diferencia ordinaria de la suma móvil de 12 meses.
- **$\nabla^2\neq\nabla_2$.** El primero es $(1-B)^2=1-2B+B^2$ (la segunda diferencia) y el segundo es $1-B^2$ (la diferencia a dos meses). La notación importa.
- **Pierden datos.** Cada operador pierde tantos valores como su retardo máximo: $\nabla\nabla_{12}$ de 240 valores deja $240-13=227$.

Sobre el logaritmo de la demanda, $\nabla\log y_t=\log(y_t/y_{t-1})$ es la tasa de crecimiento mensual y $\nabla_{12}\log y_t$, la anual. Entre junio y julio de 2024, $\nabla\log y_t=0{,}0577$ (la estación); entre julio de 2023 y julio de 2024, $\nabla_{12}\log y_t=0{,}0262$ ($2{,}6\,\%$ en el año). En promedio, $\nabla_{12}\log y_t$ vale $0{,}0316$ y corresponde a un crecimiento de $3{,}21\,\%$ anual. La desviación típica baja con cada operador: $0{,}2023$ para $\log y_t$, $0{,}0384$ para $\nabla$, $0{,}0199$ para $\nabla_{12}$ y $0{,}0195$ para $\nabla\nabla_{12}$.

*Diagrama: **El retardo $B$ como una cinta que se corre.** Cada casilla es un mes. Arriba, la demanda desde julio de 2023 hasta julio de 2024 (en logaritmos); en medio, la misma cinta corrida una casilla ($B$) y doce casillas ($B^{12}$); abajo, las restas que dan $\nabla$ y $\nabla_{12}$ en julio de 2024: $0{,}0577$ y $0{,}0262$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-6))

**Un dato atípico** (*outlier*) **se multiplica.** Si un solo valor está desviado en $\delta$, la serie $\nabla\nabla_{12}$ tiene cuatro valores afectados: $+\delta$ en $t_0$, $-\delta$ en $t_0+1$ y $t_0+12$, $+\delta$ en $t_0+13$ (los coeficientes de $1-B-B^{12}+B^{13}$). El choque de abril de 2020 aparece en la serie diferenciada y reaparece, con el signo cambiado, un año después: $\nabla_{12}\log y_t$ vale $-0{,}0253$ en abril de 2020 y $+0{,}1231$ en abril de 2021, y el segundo no es un rebote de la demanda sino el eco de la resta. Y la serie diferenciada **no es todavía ruido blanco**: la autocorrelación de $\nabla\nabla_{12}\log y_t$ es $-0{,}317$ en el retardo 1 y $-0{,}451$ en el 12, y modelar esa estructura es lo que hacen los caps. 8 y 9.

> **Laboratorio interactivo: Aplica ∇ y ∇₁₂ en orden distinto y mira cómo queda la serie y su autocorrelación**
>
> Eliges la serie (la demanda en logaritmos o en niveles, los pasajeros o una simulada con tendencia, estación y ruido) y hasta tres operaciones, cada una $\nabla$, $\nabla_{12}$ o ninguna. Antes de revelar, predices si el orden importa; después se calcula la serie en tu orden y en el contrario, y se compara con una resta. Abajo, la autocorrelación del resultado con sus bandas. ¿Qué serie queda al aplicar solo $\nabla$? ¿Y solo $\nabla_{12}$? ¿Qué ocurre con la desviación típica si se aplica una tercera operación? ¿Dónde aparece el eco de 2020?
>
> Las operaciones se aplican en el orden de los selectores. La serie simulada tiene 240 meses: tendencia lineal, la estación de la demanda (STL) y ruido, con la semilla que se muestra. Con la demanda, el choque de abril a junio de 2020 está sombreado; con ∇₁₂ vuelve a aparecer un año después con el signo contrario.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-lab-2

## Diferenciar para quitar tendencias polinomiales, demostrado

> **Imagínalo así.** De la posición de un auto se pasa a su velocidad restando posiciones, y de ahí a su aceleración restando velocidades. Si acelera de forma pareja, esa aceleración es una constante, y el «tirón» (la aceleración de la aceleración) es cero. Cada diferencia baja un escalón.

Se necesita primero un hecho sobre cómo $\nabla$ trata las potencias.

**Lema 2.6** (∇ baja el grado en uno). Si $p(t)$ es un polinomio de grado $k\ge1$ con coeficiente principal $c_k$, entonces $\nabla p(t)=p(t)-p(t-1)$ es un polinomio de grado $k-1$ con coeficiente principal $k\,c_k$.

**Demostración · [Lema 2.6](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-lema-grado).** Basta ver la potencia más alta: por el binomio, $(t-1)^k=t^k-k\,t^{k-1}+\binom k2t^{k-2}-\cdots$, de modo que $t^k-(t-1)^k=k\,t^{k-1}-\binom k2t^{k-2}+\cdots$ tiene grado $k-1$ y coeficiente principal $k$. Las potencias menores $t^j$, $j<k$, solo aportan términos de grado a lo sumo $j-1\le k-2$. Entonces $\nabla p(t)=c_k\bigl(t^k-(t-1)^k\bigr)+(\text{grado}\le k-2)$ tiene coeficiente principal $k\,c_k$ en $t^{k-1}$. $\blacksquare$

∎

**Teorema 2.7** (∇ᵏ vuelve constante a un polinomio de grado k). Si $m_t=c_0+c_1t+\cdots+c_kt^k$, entonces $\nabla^km_t=k!\,c_k$, una constante, y $\nabla^{k+1}m_t=0$.

**Demostración · [Teorema 2.7](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-teo-poli).** Por inducción en $k$. Para $k=0$, $m_t=c_0$ es constante y $\nabla^0m_t=0!\,c_0=c_0$ (y $\nabla c_0=0$). Supóngase cierto para el grado $k-1$ y sea $m_t$ de grado $k$. Por el lema, $\nabla m_t$ es un polinomio de grado $k-1$ con coeficiente principal $k\,c_k$. Por la hipótesis de inducción, $\nabla^{k-1}(\nabla m_t)=(k-1)!\cdot k\,c_k=k!\,c_k$. Como una constante tiene diferencia cero, $\nabla^{k+1}m_t=\nabla(k!\,c_k)=0$. $\blacksquare$

∎

Para $m_t=3+t-2t^2+2t^3$, la primera diferencia es de grado 2, la segunda de grado 1 y la tercera vale $3!\cdot2=12$ en todos los $t$.

*Diagrama: **La tabla de diferencias del polinomio $m_t=3+t-2t^2+2t^3$.** Cada columna es una resta de la anterior: $3,\,4,\,3,\,6,\dots$ pasa a $1,\,-1,\,3,\,\dots$, luego a $-2,\,4,\,\dots$, y la tercera columna es $12$ en todas las filas, que es $3!\cdot2$. La cuarta es cero.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-7))

Falta que lo que sobra, después de diferenciar, sea estacionario.

**Corolario 2.8** (tendencia polinomial más resto estacionario). Si $X_t=m_t+Y_t$ con $m_t$ un polinomio de grado $k$ e $Y_t$ estacionario (en sentido amplio), entonces $\nabla^kX_t=k!\,c_k+\nabla^kY_t$ es estacionario, con media $k!\,c_k$.

**Demostración · [Corolario 2.8](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-cor-estac).** Por el teorema, $\nabla^km_t=k!\,c_k$. Falta ver que $W_t=\nabla^kY_t=\sum_{j=0}^k(-1)^j\binom kjY_{t-j}=\sum_ja_jY_{t-j}$ es estacionario. Su media es $\mu_Y\sum_ja_j=\mu_Y(1-1)^k=0$ para $k\ge1$ (es el binomio de Newton), constante. Su covarianza es $\operatorname{Cov}(W_{t+h},W_t)=\sum_{i,j}a_ia_j\,\gamma_Y(h+j-i)$, que depende solo de $h$ (los $a_j$ no dependen de $t$). $\blacksquare$

∎

**Estaciones.** La diferencia estacional hace lo mismo con una estación.

**Teorema 2.9** (∇ₛ anula toda estación de periodo s). Si $p_{t+s}=p_t$ para todo $t$ (una sucesión de periodo $s$, como una estación), entonces $\nabla_sp_t=0$. Si además $m_t$ es un polinomio de grado $k\ge1$ con coeficiente principal $c_k$, entonces $\nabla_s(m_t+p_t)$ es un polinomio de grado $k-1$ con coeficiente principal $s\,k\,c_k$, y $\nabla^{k-1}\nabla_s(m_t+p_t)=s\,k!\,c_k$ es constante.

**Demostración · [Teorema 2.9](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-teo-estacional).** La primera afirmación es la definición: $\nabla_sp_t=p_t-p_{t-s}=0$. Para la segunda, $\nabla_s=\nabla(1+B+\cdots+B^{s-1})$ y el filtro $1+B+\cdots+B^{s-1}$ manda un polinomio de grado $k$ con coeficiente principal $c_k$ a otro del mismo grado con coeficiente principal $s\,c_k$ (cada uno de los $s$ retardos conserva el coeficiente principal, porque $(t-j)^k=t^k-\dots$). Luego $\nabla$ baja el grado a $k-1$ con coeficiente principal $s\,k\,c_k$ (lema), y aplicar $\nabla^{k-1}$ da, por el teorema anterior, $(k-1)!\,s\,k\,c_k=s\,k!\,c_k$. $\blacksquare$

∎

Con una tendencia lineal ($k=1$), $\nabla_{12}X_t$ ya es estacionario; con una cuadrática ($k=2$) hace falta $\nabla\nabla_{12}$. El logaritmo de la demanda se parece a lo primero (una recta de pendiente $0{,}0028$ por mes), y por eso $\nabla_{12}\log y_t$ oscila alrededor de $12\cdot0{,}0028\approx0{,}033$ (su promedio real es $0{,}0316$).

**El precio.** Diferenciar no es gratis: si $Y_t$ es ruido blanco con varianza $\sigma^2$, la serie $\nabla^kY_t$ tiene más varianza.

**Proposición 2.10** (el ruido se amplifica al diferenciar). Si $Z_t\sim\mathrm{RB}(0,\sigma^2)$, entonces $\operatorname{Var}(\nabla^kZ_t)=\binom{2k}{k}\sigma^2$. Con $k=1,2,3$, los factores son $2$, $6$ y $20$.

**Demostración · [Proposición 2.10](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-prop-varianza).** Como $\nabla^kZ_t=\sum_{j=0}^k(-1)^j\binom kjZ_{t-j}$ y los $Z_t$ no están correlacionados, la varianza es $\sigma^2\sum_{j=0}^k\binom kj^2$. Esa suma es el coeficiente de $x^k$ en $(1+x)^k(1+x)^k=(1+x)^{2k}$: al multiplicar, el coeficiente es $\sum_j\binom kj\binom k{k-j}=\sum_j\binom kj^2$ (porque $\binom k{k-j}=\binom kj$), y en el segundo miembro es $\binom{2k}k$ por el binomio. $\blacksquare$

∎

Dos consecuencias. La primera: con ruido sobre la tendencia, la diferencia de orden $k$ no queda constante sino constante más un ruido $\sqrt{\binom{2k}k}$ veces mayor, como se ve en el laboratorio de abajo: $\sqrt{20}\approx4{,}5$ con $k=3$. La segunda: si $X_t=m_t+Z_t$ con $m_t$ una recta, $\nabla X_t=\beta+Z_t-Z_{t-1}$ es un promedio móvil con una raíz sobre el círculo unitario (no invertible), asunto del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html), donde se verá que diferenciar de más tiene un costo. En suma: restar una tendencia exige saber su forma; diferenciar no exige nada, pero cuesta varianza y deja la serie sin nivel ni estación que interpretar.

> **Laboratorio interactivo: Diferencias de un polinomio: aplica ∇ a una tendencia cúbica sin ruido y mira la tabla de diferencias llegar a una constante en el tercer paso**
>
> Cuatro deslizadores fijan los coeficientes de $m_t=c_0+c_1t+c_2t^2+c_3t^3$ para $t=0,\dots,9$. Antes de aplicar, escribes cuánto crees que valdrá la constante del tercer paso; cada clic en «Aplicar ∇» agrega una columna a la tabla, y las columnas constantes se marcan. Un deslizador de ruido (con semilla) agrega $\sigma Z_t$ y muestra cómo la tabla deja de ser constante. ¿Qué pasa si $c_3=0$? ¿Y si $c_3=1$? ¿Cuánto vale la constante, en general, y cuánto se amplifica el ruido en el paso 3?
>
> m(t) = c₀ + c₁t + c₂t² + c₃t³ para t = 0, …, 9, más ruido σ·Zₜ con la semilla que se muestra. Cada clic en «Aplicar ∇» resta de cada valor el anterior y agrega una columna; la columna constante se marca en verde. Con ruido, el grado de la tendencia ya no se ve en la tabla, y el ruido crece con cada diferencia.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-lab-3

## Descomposición STL

> **Imagínalo así.** Una maleta con tres cajones: la tendencia, la estación y el resto. Se acomoda cada cajón con lo que el otro dejó mal guardado, y se repite hasta que nada se mueve. Las prendas que no caben en ningún lado (el choque de 2020) se dejan en el cajón del resto y no desordenan los otros dos.

Las medias móviles pierden los extremos, suponen una estación idéntica todos los años y se dejan arrastrar por los atípicos. El método STL, de Cleveland, Cleveland, McRae y Terpenning (1990), corrige los tres defectos. Su pieza básica es **loess** (*locally estimated scatterplot smoothing*, regresión local), una recta o una parábola ajustada en cada punto con los datos vecinos, con peso mayor para los más cercanos. STL descompone, en logaritmos, $\log y_t=T_t+S_t+R_t$ con dos lazos.

- **El lazo interior** (*inner loop*) repite seis pasos. (1) Quita la tendencia vigente: $x_t-T_t$. (2) Alisa con loess cada **subserie** (*cycle-subseries*): todos los julios por un lado, todos los agostos por otro, etcétera, con un ancho de ventana (el parámetro `seasonal`, 7 por omisión). (3) Pasa lo que salió por un filtro pasabajos (*low-pass filter*: tres medias móviles y un loess) para separar lo que en realidad es tendencia. (4) Resta eso del paso 2 y queda la estación $S_t$. (5) Quita la estación: $x_t-S_t$. (6) Alisa eso con loess (ancho `trend`, 23 por omisión) y sale la nueva tendencia $T_t$.
- **El lazo exterior** (*outer loop*), la versión **robusta** (`robust=True`), da a cada mes un peso según qué tan grande es su resto: $\rho_t=B\!\left(\dfrac{|R_t|}{6\,\mathrm{mediana}|R_t|}\right)$, con $B(u)=(1-u^2)^2$ si $|u|<1$ y $0$ si no, y repite el lazo interior con esos pesos. Un mes con resto mayor que seis veces la mediana de los restos absolutos queda con peso cero, y no mueve ni la tendencia ni la estación.

*Diagrama: **STL, con sus dos lazos.** El lazo interior de seis pasos (quitar la tendencia, alisar las subseries, filtro pasabajos, restar, quitar la estación, alisar la tendencia) produce $S_t$, $T_t$ y $R_t$. El lazo exterior calcula pesos de robustez con la función bicuadrada $B(u)$ (a la derecha) y vuelve a correr el interior. Los parámetros: `seasonal`, `trend`, `low_pass`.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-9))

En el logaritmo de la demanda, STL robusto con los valores por omisión de `statsmodels` (estacional 7, tendencia 23, pasabajos 13) da lo siguiente.

| mes | efecto, % | mes | efecto, % |
|---|---|---|---|
| ene | $-4{,}27$ | jul | $+10{,}29$ |
| feb | $-4{,}23$ | ago | $+9{,}87$ |
| mar | $-4{,}25$ | sep | $+5{,}58$ |
| abr | $-4{,}97$ | oct | $-0{,}67$ |
| may | $-0{,}95$ | nov | $-4{,}27$ |
| jun | $+4{,}70$ | dic | $-4{,}92$ |

La tendencia vale $3\,587$ GWh en enero de 2005, $4\,930$ en enero de 2015 y $6\,719$ en diciembre de 2024. El resto tiene desviación típica $0{,}0105$. Y el choque de 2020 queda en el resto, donde debe: en abril y mayo de 2020 vale $-0{,}0784$ y $-0{,}0744$ (alrededor de $7{,}5\,\%$ menos de lo esperado), porque el lazo robusto les da peso cero (junto con otros seis meses atípicos de los 240) y la tendencia sigue su curso sin hundirse. Sin la versión robusta, tendencia y estación absorben parte del choque y el resto de esos meses es de solo $-0{,}0465$ y $-0{,}0443$. Los índices que da el método clásico de la sección anterior (por ejemplo $1{,}1032$ para julio, es decir $+10{,}3\,\%$) son casi los mismos.

Dos números resumen cuánta serie es tendencia y cuánta estación. La **fuerza de la estacionalidad** (*strength of seasonality*) es $F_S=\max\{0,\,1-\operatorname{Var}(R_t)/\operatorname{Var}(S_t+R_t)\}$, y la de la tendencia, $F_T=\max\{0,\,1-\operatorname{Var}(R_t)/\operatorname{Var}(T_t+R_t)\}$ (Wang, Smith e Hyndman, 2006). En la demanda, $F_S=0{,}967$ y $F_T=0{,}997$ (cerca de 1 es que la componente domina al resto).

*Diagrama: **STL robusto de la demanda.** De arriba abajo: la serie en logaritmos, la tendencia (en GWh), el efecto estacional (en porcentaje) y el resto. En el resto, los puntos de abril y mayo de 2020, con peso robusto cero, quedan señalados: el choque no contamina a la tendencia ni a la estación.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-10))

*Diagrama: **La estación según dos métodos.** Los doce efectos estacionales de la demanda como porcentaje sobre la tendencia, por la descomposición clásica multiplicativa (índice menos 1) y por STL robusto. Los dos dibujan lo mismo (el pico de julio y agosto, el valle de abril); la diferencia mayor es de menos de un punto, y se debe a cómo cada método trata el choque de 2020.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#02-diagrama-8))

Que el resto sea pequeño no quiere decir que sea ruido blanco: su autocorrelación es $0{,}301$ en el retardo 1, fuera de la banda $\pm0{,}1265$, una dependencia de corto plazo que los modelos de los caps. 4 a 6 sí describen. Eso es «modelar el resto como proceso estacionario», y la práctica lo comprueba.

### Práctica (en la terminal): Descompón una serie mensual con `statsmodels.tsa.seasonal.STL` y con `stl` en R, y mira qué estructura le queda al resto

Vas a descomponer el logaritmo de la demanda con STL robusto y a medir la autocorrelación del resto. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así y baja los datos:

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

Si ya la tienes, solo entra en la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. En Python. Guarda este programa como `descomposicion.py` en la carpeta.

```
"""STL de la demanda eléctrica (logaritmo, periodo 12): tendencia, estación y resto, y qué estructura le queda al resto.
Uso: python descomposicion.py   (en la carpeta series, con el entorno activado; escribe descomposicion.png)"""
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.tsa.seasonal import STL
from statsmodels.tsa.stattools import acf

from series import demanda

y = demanda()                                   # GWh, ene-2005 a dic-2024
ly = np.log(y)                                  # la estación crece con el nivel: se descompone el logaritmo
res = STL(ly, period=12, robust=True).fit()     # seasonal=7, trend=23 y 15 vueltas externas, los valores por defecto

est = res.seasonal.groupby(res.seasonal.index.month).mean()
print("efecto estacional medio por mes (%):", np.round(100 * (np.exp(est.values) - 1), 2))
print("tendencia (GWh) ene-2005, ene-2015, dic-2024:", np.round(np.exp(res.trend.iloc[[0, 120, 239]]).values))
print("desviación típica del resto: %.4f" % res.resid.std())
print("resto de abril y mayo de 2020:", np.round(res.resid["2020-04":"2020-05"].values, 4))
print("meses con peso robusto 0:", [d.strftime("%Y-%m") for d in res.weights.index[res.weights == 0]])
fs = 1 - res.resid.var() / (res.resid + res.seasonal).var()
ft = 1 - res.resid.var() / (res.resid + res.trend).var()
print("fuerza de la estacionalidad %.3f, de la tendencia %.3f" % (fs, ft))

r = acf(res.resid, nlags=24)
banda = 1.96 / np.sqrt(len(res.resid))
fuera = [k for k in range(1, 25) if abs(r[k]) > banda]
print("autocorrelación del resto: r1 = %.3f, r12 = %.3f; banda %.4f; retardos fuera (1 a 24): %s" % (r[1], r[12], banda, fuera))

fig = res.plot()
fig.set_size_inches(9, 7)
plt.tight_layout()
plt.savefig("descomposicion.png", dpi=120)
plt.show()
```

```
python descomposicion.py
```

2. En R. Guarda este guion como `descomposicion.R` y córrelo con `Rscript descomposicion.R`, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador: `stl` es del paquete `stats`, que ya viene incluido, y no hace falta instalar nada.

```
# STL de la demanda eléctrica (logaritmo, periodo 12) con stats::stl: tendencia, estación y resto
d <- read.csv("https://aaramirez.github.io/mate-series-de-tiempo/datos/demanda.csv")
ly <- log(ts(d$demanda, start = c(2005, 1), frequency = 12))
fit <- stl(ly, s.window = 7, robust = TRUE)          # el mismo ancho estacional que statsmodels (7)
comp <- fit$time.series
est <- tapply(comp[, "seasonal"], cycle(ly), mean)
cat("efecto estacional medio por mes (%):", round(100 * (exp(est) - 1), 2), "\n")
cat("tendencia (GWh) ene-2005, ene-2015, dic-2024:", round(exp(comp[c(1, 121, 240), "trend"])), "\n")
resto <- comp[, "remainder"]
cat("desviación típica del resto:", round(sd(resto), 4), "\n")
cat("resto de abril y mayo de 2020:", round(resto[184:185], 4), "\n")
cat("fuerza de la estacionalidad:", round(1 - var(resto) / var(resto + comp[, "seasonal"]), 3),
    " de la tendencia:", round(1 - var(resto) / var(resto + comp[, "trend"]), 3), "\n")
r <- acf(resto, lag.max = 24, plot = FALSE)$acf[, 1, 1]
cat("autocorrelación del resto: r1 =", round(r[2], 3), " r12 =", round(r[13], 3), "\n")
png("descomposicion-r.png", width = 900, height = 700)
plot(fit)
dev.off()
```

**Qué observar:** que julio es $+10{,}29\,\%$ y abril $-4{,}97\,\%$, y que la tendencia pasa de $3\,587$ a $6\,719$ GWh; que el resto tiene desviación típica $0{,}0105$ y que abril y mayo de 2020 valen $-0{,}0784$ y $-0{,}0744$ (dos de los ocho meses con peso robusto 0), de modo que el choque cae en el resto y no en la tendencia; que las fuerzas son $0{,}967$ y $0{,}997$; y que el resto **no** es ruido blanco: $r_1=0{,}301$ queda fuera de la banda $0{,}1265$, aunque en el retardo 12 ($-0{,}117$) la barra quedó dentro de la banda, es decir, la estación se quitó. R da cifras cercanas pero no idénticas (resto de $0{,}0107$, $r_1=0{,}291$), porque `stl` hace una vuelta interior y `statsmodels` dos.

> **En la práctica.** **Dónde vive la descomposición.** `statsmodels.tsa.seasonal` trae `seasonal_decompose` (la clásica), `STL` y `MSTL` (*multiple seasonal-trend decomposition using loess*, varias estaciones a la vez, como la diaria y la semanal del consumo eléctrico por hora); en R, `stats::stl` y `decompose`, y `forecast` y `fable` ofrecen las suyas. La estadística oficial usa la familia **X-13ARIMA-SEATS** (Oficina del Censo de los Estados Unidos; SEATS: *signal extraction in ARIMA time series*, extracción de señal) y **TRAMO-SEATS** (Banco de España), que primero corrigen atípicos y efectos de calendario con un modelo ARIMA (*autoregressive integrated moving average*, autorregresivo integrado de promedios móviles) y luego descomponen; muchas series «desestacionalizadas» de los institutos de estadística salen de ahí. Un operador del sistema eléctrico, o una empresa de telecomunicaciones que pronostica tráfico de red, empieza el pronóstico por este capítulo: separar el crecimiento y los ciclos semanal y anual de lo que de verdad es novedad. Prophet, muy usado, descompone en tendencia, estación y feriados y, por omisión, suma las componentes (admite la forma multiplicativa): vale lo de la sección 1 sobre el logaritmo.

## Ejercicios

**Ejercicio 2.1** ★☆☆. Calcula $\nabla^2m_t$ para $m_t=2t^2-3t+7$ y confirma que coincide con $2!\,c_2$. ¿Cuánto da $\nabla^3m_t$?

**Pista.** $\nabla m_t=m_t-m_{t-1}$. Expande $(t-1)^2$.

**Solución.** $m_{t-1}=2(t-1)^2-3(t-1)+7=2t^2-4t+2-3t+3+7=2t^2-7t+12$, y $\nabla m_t=(2t^2-3t+7)-(2t^2-7t+12)=4t-5$. Entonces $\nabla^2m_t=(4t-5)-(4(t-1)-5)=4=2!\cdot2$. Y $\nabla^3m_t=0$.

**Ejercicio 2.2** ★☆☆. Calcula la media móvil de 3 términos de $4,\ 7,\ 5,\ 9,\ 12,\ 10,\ 14$. ¿Cuántos valores quedan y cuántos se pierden en cada extremo?

**Pista.** Con $q=1$, $\hat m_t=\frac13(x_{t-1}+x_t+x_{t+1})$.

**Solución.** Quedan cinco valores: $\frac{16}3=5{,}33$; $7$; $\frac{26}3=8{,}67$; $\frac{31}3=10{,}33$ y $12$. Se pierde un valor en cada extremo, $q=1$.

**Ejercicio 2.3** ★★☆. Con el índice estacional multiplicativo de julio, $1{,}1032$, y el de junio, $1{,}0486$, desestacionaliza la demanda de junio de 2024 ($6\,889$ GWh) y la de julio ($7\,298$ GWh) y calcula el crecimiento de junio a julio, antes y después. ¿Y con la estación aditiva ($+507{,}5$ en julio, $+247{,}6$ en junio)?

**Pista.** Desestacionalizar es dividir (modelo multiplicativo) o restar (modelo aditivo) el efecto del mes.

**Solución.** Multiplicativo: $6\,889/1{,}0486=6\,570$ y $7\,298/1{,}1032=6\,615$, un crecimiento de $0{,}7\,\%$ (contra $5{,}9\,\%$ sin ajustar). Aditivo: $6\,889-247{,}6=6\,641$ y $7\,298-507{,}5=6\,791$, un crecimiento de $2{,}3\,\%$. El aditivo quita en 2024 los mismos GWh que en 2005, de menos, y deja a julio sobrestimado.

**Ejercicio 2.4** ★★☆. Demuestra que la media móvil de $2q+1$ términos aplicada a $m_t=ct^2$ da $ct^2+c\,\dfrac{q(q+1)}3$. ¿Qué sesgo tiene con $q=1$ y con $q=6$?

**Pista.** $\sum_{j=-q}^{q}j=0$ y $\sum_{j=-q}^qj^2=2\sum_{j=1}^qj^2=\dfrac{q(q+1)(2q+1)}3$.

**Solución.** $\frac1{2q+1}\sum_jc(t+j)^2=c\left[t^2+\frac{2t}{2q+1}\sum_jj+\frac1{2q+1}\sum_jj^2\right]=ct^2+c\,\frac{q(q+1)}3$. El sesgo es $\frac23c$ con $q=1$ y $14c$ con $q=6$: crece con el cuadrado del ancho, y por eso una media móvil ancha aplana las curvas.

**Ejercicio 2.5** ★★☆. Con `series.py`, calcula $\nabla\nabla_{12}\log y_t$ y $\nabla_{12}\nabla\log y_t$ de la demanda y comprueba que son iguales; calcula la desviación típica de ambas y de $\nabla^2\nabla_{12}\log y_t$ (una diferencia de más). ¿Qué indica el aumento?

**Pista.** Con `pandas`: `ly.diff().diff(12)` y `ly.diff(12).diff()`; la comparación, con `(a - b).abs().max()`.

**Solución.** La diferencia máxima es $0$ (conmutan) y quedan $227$ valores. La desviación típica de $\nabla\nabla_{12}\log y_t$ es $0{,}0195$ y la de $\nabla^2\nabla_{12}\log y_t$ es $0{,}0317$: la varianza se multiplica por más de $2{,}6$ sin quitar nada. Una desviación típica que **sube** al agregar una diferencia es la señal de haber diferenciado de más (cap. 7).

**Ejercicio 2.6** ★★★. Demuestra que $\operatorname{Var}(\nabla^kZ_t)=\binom{2k}k\sigma^2$ para ruido blanco, y calcula $\operatorname{Var}(\nabla\nabla_{12}Z_t)$. Con ello predice la desviación típica de $\nabla\nabla_{12}\log y_t$ a partir de la del resto de STL ($0{,}0105$) y compárala con la observada ($0{,}0195$).

**Pista.** La suma de cuadrados de los coeficientes de $(1-B)^k$ es $\sum_j\binom kj^2$; usa $(1+x)^k(1+x)^k$. Para $\nabla\nabla_{12}$ los coeficientes son $1,-1,-1,1$.

**Solución.** La primera parte es la proposición [Proposición 2.10](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html#st02-prop-varianza). Para $\nabla\nabla_{12}Z_t=Z_t-Z_{t-1}-Z_{t-12}+Z_{t-13}$ los coeficientes son $1,-1,-1,1$ en cuatro retardos distintos, así que la varianza es $4\sigma^2$ (la desviación típica es $2\sigma$). La predicción es $2\cdot0{,}0105=0{,}0210$, cerca de lo observado ($0{,}0195$) pero no igual: vale si el resto es ruido blanco, y el de la demanda tiene autocorrelación ($0{,}301$ en el retardo 1) que cambia algo la cuenta.

**Ejercicio 2.7** ★★★. Demuestra que un filtro simétrico con $\sum_ja_j=1$ conserva también un polinomio cúbico si y solo si $\sum_jj^2a_j=0$. Comprueba que los pesos $(-3,12,17,12,-3)/35$ cumplen la condición y explica por qué no pueden ser todos positivos.

**Pista.** Expande $(t+j)^3=t^3+3t^2j+3tj^2+j^3$ y usa la simetría para anular las potencias impares de $j$.

**Solución.** $\sum_ja_j(t+j)^3=t^3\sum a_j+3t^2\sum ja_j+3t\sum j^2a_j+\sum j^3a_j=t^3+3t\sum_jj^2a_j$, porque los momentos impares se anulan por la simetría. El filtro conserva el cúbico si y solo si $3t\sum j^2a_j=0$ para todo $t$, es decir $\sum j^2a_j=0$. Con $(-3,12,17,12,-3)/35$: suman $35/35=1$ y $\sum j^2a_j=\frac{2(12\cdot1-3\cdot4)}{35}=0$. Con todos los pesos positivos, $\sum j^2a_j>0$: un filtro que respeta curvas debe tener pesos negativos.

**Ejercicio 2.8** ★★★. Un solo mes de la serie, $t_0$, está desviado en $\delta$ (un atípico aditivo). Halla cuáles valores de $\nabla\nabla_{12}X_t$ quedan afectados y en cuánto. ¿Qué pasa con $\nabla_{12}X_t$ sola?

**Pista.** El atípico entra en $\nabla\nabla_{12}X_t=X_t-X_{t-1}-X_{t-12}+X_{t-13}$ cuando $t$, $t-1$, $t-12$ o $t-13$ vale $t_0$.

**Solución.** Quedan afectados $t=t_0$ (con $+\delta$), $t_0+1$ (con $-\delta$), $t_0+12$ (con $-\delta$) y $t_0+13$ (con $+\delta$): cuatro valores, con los coeficientes de $1-B-B^{12}+B^{13}$. En $\nabla_{12}X_t=X_t-X_{t-12}$ son dos: $+\delta$ en $t_0$ y $-\delta$ en $t_0+12$.

## Con la IA

### Prompt para la IA: Revisa mi limpieza de la serie

```
Te paso el gráfico de una serie mensual, su media por año y la desviación típica del resto después de descomponerla. Dime, en orden: si la estación es aditiva o multiplicativa y si conviene el logaritmo; qué ancho de media móvil o qué parámetros de STL usarías; si debo restar la tendencia estimada o diferenciar y qué cuesta cada opción; qué meses tienen un resto atípico; y qué autocorrelación le queda al resto, para saber qué modelo estacionario probar.
```

## La idea clave

Una serie con tendencia y estación se limpia de dos maneras: estimándolas y restándolas, o quitándolas con diferencias. Con el modelo clásico $X_t=m_t+s_t+Y_t$ (aditivo) o su logaritmo (multiplicativo, el caso de la demanda, cuya amplitud estacional crece con el nivel), una media móvil simétrica deja pasar las rectas y la $2\times12$ elimina una estación fija de periodo 12; los promedios por mes, centrados, dan los índices estacionales (julio $+10{,}3\,\%$, abril $-5{,}5\,\%$), y STL, robusto, deja el choque de 2020 en el resto. Con diferencias, $\nabla^k$ vuelve constante un polinomio de grado $k$ y $\nabla_s$ anula una estación de periodo $s$, pero amplifica el ruido ($\binom{2k}k$ veces la varianza) y multiplica cada atípico. El resto, en cualquier caso, es lo que se modela.

*Lo que no es estacionario se modela aparte o se quita con diferencias, y lo que queda se modela como proceso estacionario.*

## Pruébate

### Pruébate

- **¿Por qué la demanda se descompone en logaritmos y no en GWh?**
  Respuesta: Porque la amplitud de la estación crece con el nivel (casi el mismo porcentaje): en logaritmos el producto se vuelve suma y la amplitud queda constante.
- **¿Por qué se exige $\sum_{j=1}^ds_j=0$ en el modelo clásico?**
  Respuesta: Porque sin ella se puede pasar una constante de la estación a la tendencia sin cambiar la serie.
- **¿Por qué la media móvil $2\times12$ elimina la estación de periodo 12 y la de 13 términos iguales no?**
  Respuesta: Porque con los pesos $\frac1{24}$ en los extremos suma doce meses consecutivos (suma cero); con 13 pesos iguales sobra un valor y queda $s_{t+6}/13$.
- **¿Qué da $\nabla^3$ de un polinomio de grado 3 con coeficiente principal $c_3$, y de uno de grado 2?**
  Respuesta: Da la constante $3!\,c_3=6c_3$ en el primero y cero en el segundo.
- **¿Por qué conviene STL robusto cuando hay un choque como el de 2020?**
  Respuesta: Porque da peso cero a los meses con resto muy grande, y el choque se queda en el resto sin deformar la tendencia ni la estación.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se construye el regresor de Semana Santa, una fecha que se mueve de un año a otro, y por qué no lo absorbe una estación fija de 12 meses?
   Pista: busca «Easter effect regressor X-13ARIMA-SEATS».
2. ¿En qué orden extrae MSTL cada estación y qué hace con el resto después de la última?
   Pista: busca «MSTL Bandara Hyndman Dokumentov iterative STL».
3. ¿Qué son los filtros de Henderson y de Spencer y cómo se construyen sus pesos?
   Pista: busca «Henderson moving average weights seasonal adjustment».
4. ¿Qué es el filtro de Hodrick-Prescott y en qué se diferencia de una media móvil para estimar una tendencia?
   Pista: busca «Hodrick-Prescott filter statsmodels hpfilter».
5. ¿Cómo se elige el ancho de una media móvil o de un loess de manera automática?
   Pista: busca «cross-validation bandwidth loess smoothing parameter».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · Hyndman y Athanasopoulos, libro libre en línea; su cap. 3 trata la descomposición, en inglés
- [STL: A Seasonal-Trend Decomposition Procedure Based on Loess](https://www.scb.se/contentassets/ca21efb41fee47d293bbee5bf7be7fb3/stl-a-seasonal-trend-decomposition-procedure-based-on-loess.pdf) · el artículo original de Cleveland, Cleveland, McRae y Terpenning (1990), en inglés
- [statsmodels: STL](https://www.statsmodels.org/stable/generated/statsmodels.tsa.seasonal.STL.html) · la clase de la práctica
- [X-13ARIMA-SEATS](https://www.census.gov/data/software/x13as.X-13ARIMA-SEATS.html) · el programa de la Oficina del Censo de los Estados Unidos para la desestacionalización oficial

---

# La predicción lineal en el espacio de Hilbert L²

*Predecir es proyectar. Las variables aleatorias de varianza finita forman un espacio de Hilbert, $L^2$, donde la covarianza es un producto escalar, «no correlacionadas» quiere decir «perpendiculares» y el mejor predictor lineal de $X_{n+1}$ es su proyección sobre lo que generan los valores observados. De esa sola idea sale el capítulo: el error de predicción es ortogonal a todo el pasado, los coeficientes resuelven un sistema con una matriz de Toeplitz, la autocorrelación parcial es el último coeficiente de ese sistema (en un AR(2) con coeficientes $0{,}5$ y $0{,}3$ vale $0{,}7143$; $0{,}3$ y después cero), las sumas infinitas de ruido blanco convergen en media cuadrática cuando los pesos son de cuadrado sumable, y el teorema de Wold dice que todo proceso estacionario es una media móvil de sus innovaciones más una parte que se predice sin error. Con la demanda, el crecimiento mensual deja un $71{,}6\,\%$ de su varianza sin explicar si se usa un solo mes del pasado y un $20{,}2\,\%$ si se usan doce.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html.

El material de Matemática está en proceso de curado: puede tener errores.

En los capítulos anteriores se describió la serie ([cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html): estacionariedad, autocovarianza) y se le quitaron la tendencia y la estación ([cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html)). Este capítulo contesta la pregunta que motiva todo el curso: **dado lo observado hasta hoy, ¿cuál es la mejor estimación de mañana?** La respuesta es geométrica y cabe en una frase: se proyecta el valor futuro sobre el espacio que generan los valores pasados. Lo demás son consecuencias, y casi todas se demuestran con el teorema de Pitágoras.

Se trabaja con procesos de **media cero**: si $\mu\ne0$, se resta de cada valor y se suma de vuelta al final. Los ejemplos numéricos son tres. Un **AR(2)** (autorregresivo de orden 2) con $X_t=0{,}5X_{t-1}+0{,}3X_{t-2}+Z_t$ y $\sigma^2=1$, cuyas autocovarianzas se calculan exactas ($\gamma(0)=2{,}2436$; $\gamma(1)=1{,}6026$; $\gamma(2)=1{,}4744$). Un **MA(1)** (promedio móvil de orden 1) con $\theta=0{,}5$. Y la **demanda eléctrica**, no en niveles sino en su crecimiento mensual $w_t=\nabla\log y_t$ (239 valores, [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html)), con autocorrelaciones muestrales $\hat\rho(1)=0{,}533$, $\hat\rho(2)=0{,}049$, $\hat\rho(3)=-0{,}375$ y $\hat\rho(12)=0{,}839$. No es estacionaria (su media cambia con el mes por la estación fija), pero sirve para ver el método.

*Diagrama: **La predicción lineal en seis pasos.** Del pasado elegido al predictor y a su error, con la comprobación de que el error es ortogonal a todo lo observado. La flecha de vuelta agrega un valor más del pasado; a la derecha, lo que da con el AR(2): con un valor el error es $1{,}0989$, con dos baja a $1$ y con tres el tercer coeficiente es cero.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-1))

## Las variables de varianza finita como espacio de Hilbert (desarrollado en Álgebra lineal avanzada)

> **Imagínalo así.** Una flecha tiene longitud, se suma con otra y forma un ángulo con ella. Las variables de varianza finita igual: tienen longitud (su desviación típica), y el coseno del ángulo con otra es su correlación. Predecir será bajar una perpendicular.

El conjunto $L^2=L^2(\Omega,\mathcal F,P)$ de las variables aleatorias $X$ con $E(X^2)<\infty$ (identificando las que son iguales con probabilidad 1) es un espacio vectorial real. Está bien definido: como $|XY|\le(X^2+Y^2)/2$, el producto $XY$ tiene esperanza finita. Con

$$
\langle X,Y\rangle=E(XY),\qquad \|X\|=\sqrt{E(X^2)},\tag{3.1}
$$

se cumplen la bilinealidad, la simetría, $\langle X,X\rangle=0\Rightarrow X=0$ casi seguramente, la **desigualdad de Cauchy-Schwarz** (*Cauchy-Schwarz inequality*) $|\langle X,Y\rangle|\le\|X\|\|Y\|$ y la desigualdad triangular. La distancia entre dos variables es $\|X-Y\|$, y su cuadrado es el **error cuadrático medio** (*mean squared error*, ECM) $E(X-Y)^2$. Que $X_n\to X$ **en media cuadrática** (*in mean square*, o en $L^2$) significa $E(X_n-X)^2\to0$.

**Teorema 3.1** (Riesz-Fischer: $L^2$ es completo). Toda sucesión de Cauchy de $L^2$ converge en media cuadrática a un elemento de $L^2$. En consecuencia, $L^2$ con el producto escalar [(3.1)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-producto) es un **espacio de Hilbert** (*Hilbert space*): un espacio con producto escalar y completo.

Se enuncia sin demostración: está en [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/14-espacios-de-hilbert.html), y los modos de convergencia en [Probabilidades avanzadas](https://aaramirez.github.io/mate-probabilidades-avanzadas/05-modos-de-convergencia.html). Lo que importa es el diccionario de la figura. Para variables de **media cero**: $\|X\|^2=\operatorname{Var}X$, $\langle X,Y\rangle=\operatorname{Cov}(X,Y)$, el coseno del ángulo es la correlación, y *perpendiculares* quiere decir *no correlacionadas*.

*Diagrama: **Las variables como flechas.** $X$ y $Y$ forman un ángulo de $36{,}9^\circ$ cuando su correlación es $0{,}8$; $Z$ es perpendicular a $X$, es decir, no está correlacionada con ella. A la derecha, el diccionario entre la geometría y la probabilidad que se usa en todo el capítulo.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-2))

Un proceso estacionario de media cero $\{X_t\}$ es una colección de vectores de $L^2$, y su autocovarianza es el producto escalar entre dos de ellos, $\gamma(h)=\langle X_{t+h},X_t\rangle$. Esto explica de golpe un resultado del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html): la matriz de autocovarianzas de $X_1,\dots,X_n$, $\Gamma_n=[\gamma(i-j)]$, es la **matriz de Gram** (*Gram matrix*) de esos vectores, y una matriz de Gram es siempre definida no negativa porque, para cualquier vector $a$,

$$
a^\top\Gamma_na=\sum_{i,j}a_ia_j\langle X_i,X_j\rangle=\Bigl\|\sum_ja_jX_j\Bigr\|^2\ge0 .\tag{3.2}
$$

El subespacio $H_n=\operatorname{gen}\{X_1,\dots,X_n\}$ de las combinaciones lineales de lo observado tiene dimensión finita y por eso es cerrado. Con pasado infinito, $\overline{H}_t$ es la **clausura** del subespacio generado por $\{X_s:s\le t\}$ (añade los límites en media cuadrática).

**Proposición 3.2** (el producto escalar es continuo). Si $X_n\to X$ y $Y_n\to Y$ en media cuadrática, entonces $\langle X_n,Y_n\rangle\to\langle X,Y\rangle$ y $\|X_n\|\to\|X\|$. En particular $E(X_n)\to E(X)$.

**Demostración · [Proposición 3.2](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-prop-continuidad).** Por Cauchy-Schwarz, $|\langle X_n,Y_n\rangle-\langle X,Y\rangle|\le|\langle X_n-X,Y_n\rangle|+|\langle X,Y_n-Y\rangle|\le\|X_n-X\|\|Y_n\|+\|X\|\|Y_n-Y\|$. Los dos sumandos tienden a cero: $\|X_n-X\|\to0$, $\|Y_n-Y\|\to0$ y $\|Y_n\|$ está acotada (converge a $\|Y\|$, pues $|\|Y_n\|-\|Y\||\le\|Y_n-Y\|$). La esperanza es el producto escalar con la constante $1$, que está en $L^2$. $\blacksquare$

∎

Permite intercambiar límites y esperanzas en las sumas infinitas (sección 5).

## La esperanza condicional como el mejor predictor y la proyección como el mejor predictor lineal

> **Imagínalo así.** Para adivinar la demanda de mañana vale cualquier regla que mire lo observado. De todas, la mejor en error cuadrático medio es una sola; y entre las **sencillas** (sumas con pesos) también hay una sola mejor: la que se obtiene bajando una perpendicular.

Sea $Y$ la variable que se quiere predecir y $X_1,\dots,X_n$ lo observado. Se busca una función $g(X_1,\dots,X_n)$ que minimice $E(Y-g)^2$. Sin restricción sobre $g$, la respuesta es completa y corta.

**Teorema 3.3** (la esperanza condicional es el mejor predictor). Si $Y\in L^2$, entre todas las funciones $g(X_1,\dots,X_n)$ con $E\,g^2<\infty$, el ECM $E(Y-g)^2$ se minimiza en $g^*=E(Y\mid X_1,\dots,X_n)$.

**Demostración · [Teorema 3.3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-teo-condicional).** Se escribe $Y-g=(Y-g^*)+(g^*-g)$. La propiedad que **define** la esperanza condicional es $E[h\,(Y-g^*)]=0$ para toda función $h$ de $X_1,\dots,X_n$ con $E\,h^2<\infty$ (se vio en [Probabilidades avanzadas](https://aaramirez.github.io/mate-probabilidades-avanzadas/04-esperanza-condicional.html)). Como $h=g^*-g$ es una de esas funciones, el producto cruzado se anula y $E(Y-g)^2=E(Y-g^*)^2+E(g^*-g)^2\ge E(Y-g^*)^2$, con igualdad solo si $g=g^*$ casi seguramente. $\blacksquare$

∎

Pero calcularlo exige la distribución conjunta, y de una sola serie solo se estiman medias y covarianzas, los datos de una predicción **lineal**. Y las dos pueden diferir mucho.

*Diagrama: **Esperanza condicional frente a predictor lineal.** Con $X$ normal estándar y $Y=X^2$ (200 valores, semilla 2026), la esperanza condicional $E(Y\mid X)=X^2$ pasa por todos los puntos y su error es $0$; el mejor predictor lineal es la recta horizontal $Y=1$, porque $\operatorname{Cov}(X,X^2)=E(X^3)=0$, y su error cuadrático medio es $E(X^2-1)^2=3-1=2$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-4))

Si $(Y,X_1,\dots,X_n)$ es normal conjunta, la esperanza condicional **es lineal** y coincide con el predictor lineal ([Probabilidad](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)): en el mundo gaussiano usar solo covarianzas no pierde nada. Fuera de él, de aquí en adelante «predictor» quiere decir el mejor *entre los lineales*.

**Teorema 3.4** (teorema de la proyección). Sea $M$ un subespacio cerrado de un espacio de Hilbert $H$ y $Y\in H$. Existe un único $\hat Y\in M$ con $\|Y-\hat Y\|=\min_{Z\in M}\|Y-Z\|$. Además, para $\hat Y\in M$ son equivalentes: (a) $\hat Y$ es el minimizador; (b) $Y-\hat Y\perp M$, es decir, $\langle Y-\hat Y,Z\rangle=0$ para todo $Z\in M$. Se llama $\hat Y=P_MY$ a la **proyección ortogonal** (*orthogonal projection*) de $Y$ sobre $M$.

La **existencia** usa la completitud y se demuestra en [Álgebra lineal avanzada](https://aaramirez.github.io/mate-algebra-lineal-avanzada/14-espacios-de-hilbert.html); en dimensión finita, como $H_n$, son las [proyecciones](https://aaramirez.github.io/mate-algebra-lineal-avanzada/08-gram-schmidt-y-proyecciones.html) de siempre. La **caracterización por ortogonalidad** sí se demuestra: es la que se usa todo el capítulo.

**Demostración · [Teorema 3.4](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-teo-proyeccion).** (b)$\Rightarrow$(a). Sea $\hat Y\in M$ con $Y-\hat Y\perp M$ y $Z\in M$ cualquiera. Como $\hat Y-Z\in M$, el vector $Y-\hat Y$ es perpendicular a $\hat Y-Z$ y vale Pitágoras:

$$
\|Y-Z\|^2=\|Y-\hat Y\|^2+\|\hat Y-Z\|^2\ \ge\ \|Y-\hat Y\|^2 ,\tag{3.3}
$$

con igualdad si y solo si $Z=\hat Y$. Eso prueba que $\hat Y$ es un minimizador y que es único. (a)$\Rightarrow$(b). Sea $\hat Y$ un minimizador, $Z\in M$ y $t\in\mathbb R$. Como $\hat Y+tZ\in M$, $\|Y-\hat Y-tZ\|^2=\|Y-\hat Y\|^2-2t\langle Y-\hat Y,Z\rangle+t^2\|Z\|^2\ge\|Y-\hat Y\|^2$ para todo $t$, es decir, $-2t\langle Y-\hat Y,Z\rangle+t^2\|Z\|^2\ge0$. Para $t>0$ esto da $\langle Y-\hat Y,Z\rangle\le t\|Z\|^2/2$, y para $t<0$ da $\langle Y-\hat Y,Z\rangle\ge t\|Z\|^2/2$; haciendo $t\to0$ por los dos lados queda $\langle Y-\hat Y,Z\rangle=0$. $\blacksquare$

∎

*Diagrama: **El triángulo rectángulo de la proyección.** El plano $M$ son las combinaciones lineales de lo observado; $\hat Y$ es el pie de la perpendicular desde $Y$, y cualquier otro predictor lineal $Z$ cae más lejos por el teorema de Pitágoras [(3.3)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-pit). Con el AR(2), $\|\hat X_{n+1}\|^2+v_n=\gamma(0)$: con un valor es $1{,}1447+1{,}0989$ y con dos, $1{,}2436+1$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-3))

De [(3.3)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-pit) con $Z=0$ sale una identidad que se usará mucho: $\|Y\|^2=\|\hat Y\|^2+\|Y-\hat Y\|^2$. Para una serie, se define el **mejor predictor lineal** (*best linear predictor*) de $X_{n+h}$ dados $X_1,\dots,X_n$ como la proyección $P_nX_{n+h}$ sobre $H_n$, y su **error cuadrático medio** $v_n(h)=E(X_{n+h}-P_nX_{n+h})^2$. Para $h=1$ se escribe $\hat X_{n+1}=P_nX_{n+1}$ y $v_n=v_n(1)$. Como $H_n$ tiene dimensión finita, el predictor siempre existe y es único.

> **Laboratorio interactivo: Proyecta Xₙ₊₁ sobre el pasado en un dibujo de vectores: agrega un retardo cada vez y mira cómo baja el error de predicción**
>
> Se dibuja $X_{n+1}$ como el diámetro de una semicircunferencia y su proyección sobre los $k$ valores más recientes como un punto del arco (Tales: el error es perpendicular a la proyección). Eliges un proceso (AR(1), AR(2), MA(1) o el crecimiento mensual de la demanda) y agregas retardos de a uno: el punto sube por el arco hacia $X_{n+1}$ y las barras muestran cuánto baja el error. ¿En qué retardo se detiene el descenso en un AR(1)? ¿Y en un MA(1)? Con la demanda, ¿por qué el error se desploma en el retardo 8 (de $43{,}0\,\%$ a $29{,}1\,\%$) y vuelve a bajar al llegar al 12?
>
> Izquierda: el vector Xₙ₊₁ es el diámetro; su proyección sobre los k valores más recientes cae en la semicircunferencia (Tales: el error es perpendicular a la proyección). Al agregar un retardo el punto sube por el arco hacia Xₙ₊₁. Derecha: el cuadrado del error, en unidades de γ(0), para cada k.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-lab-1

$P_nX_{n+1}$ es la regresión lineal de $X_{n+1}$ sobre los $n$ valores anteriores, y la ortogonalidad del error son las ecuaciones normales de [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), con retardos como regresores.

## Las ecuaciones de predicción y la matriz de Toeplitz

> **Imagínalo así.** Para predecir el miércoles con el lunes y el martes se buscan dos pesos. Los fija una condición de sentido común: lo que sobra después de predecir no debe tener **nada que ver** con lo usado, porque si no, quedaría información sin aprovechar.

**Teorema 3.5** (ecuaciones de predicción). Sea $\{X_t\}$ estacionario de media cero con autocovarianza $\gamma$. El mejor predictor lineal a un paso con $n$ valores es $\hat X_{n+1}=\sum_{j=1}^n\phi_{nj}X_{n+1-j}$, donde $\phi_n=(\phi_{n1},\dots,\phi_{nn})^\top$ es cualquier solución de

$$
\Gamma_n\,\phi_n=\gamma_n,\qquad \Gamma_n=[\gamma(i-j)]_{i,j=1}^n,\quad \gamma_n=(\gamma(1),\dots,\gamma(n))^\top .\tag{3.4}
$$

El error cuadrático medio es

$$
v_n=\gamma(0)-\phi_n^\top\gamma_n .\tag{3.5}
$$

Si $\Gamma_n$ es invertible, la solución $\phi_n=\Gamma_n^{-1}\gamma_n$ es única.

**Demostración · [Teorema 3.5](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-teo-ecuaciones).** Por el teorema de la proyección, $\hat X_{n+1}=\sum_j\phi_{nj}X_{n+1-j}$ es el predictor si y solo si el error es ortogonal a cada generador de $H_n$: $\langle X_{n+1}-\sum_j\phi_{nj}X_{n+1-j},\,X_{n+1-k}\rangle=0$ para $k=1,\dots,n$. Desarrollando, $\gamma(k)-\sum_j\phi_{nj}\gamma(k-j)=0$, y como $\gamma$ es par, $\gamma(k-j)=\gamma(j-k)$: es la fila $k$ de [(3.4)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-pred). Para el error, $e=X_{n+1}-\hat X_{n+1}$ es ortogonal a $\hat X_{n+1}\in H_n$, luego $\|X_{n+1}\|^2=\|\hat X_{n+1}\|^2+\|e\|^2$ y $v_n=\gamma(0)-\|\hat X_{n+1}\|^2$; pero $\|\hat X_{n+1}\|^2=\phi_n^\top\Gamma_n\phi_n=\phi_n^\top\gamma_n$ por [(3.4)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-pred). Si $\Gamma_n$ es invertible la solución es única. $\blacksquare$

∎

La matriz $\Gamma_n$ es simétrica y **cada diagonal repite el mismo valor**: su entrada $(i,j)$ solo depende de $|i-j|$. Una matriz así se llama de **Toeplitz** (*Toeplitz matrix*). Con el AR(2) y tres valores del pasado, en unidades de $\gamma(0)$ (el sistema no cambia si se divide todo entre $\gamma(0)$, y entonces la diagonal vale 1 y el lado derecho son autocorrelaciones),

$$
\begin{pmatrix}1&0{,}7143&0{,}6571\\0{,}7143&1&0{,}7143\\0{,}6571&0{,}7143&1\end{pmatrix}\begin{pmatrix}0{,}5\\0{,}3\\0\end{pmatrix}=\begin{pmatrix}0{,}7143\\0{,}6571\\0{,}5429\end{pmatrix},
$$

es decir, $\hat X_4=0{,}5X_3+0{,}3X_2+0\cdot X_1$ y el error vale $1-0{,}5\cdot0{,}7143-0{,}3\cdot0{,}6571-0=0{,}4457$ de $\gamma(0)$, que es $1{,}0$ en la escala original. El tercer coeficiente es cero: el AR(2) no necesita un tercer retardo.

*Diagrama: **El sistema del AR(2) con tres valores.** La matriz de Toeplitz de autocorrelaciones (cada tono es una diagonal) por el vector $(0{,}5;\ 0{,}3;\ 0)$ da el vector $(0{,}7143;\ 0{,}6571;\ 0{,}5429)$, que son las tres primeras autocorrelaciones corridas un lugar: se comprueba fila por fila.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-5))

**El caso más simple.** Para un AR(1), $X_t=\phi X_{t-1}+Z_t$, $\gamma(h)=\sigma^2\phi^{|h|}/(1-\phi^2)$ y la propuesta $\phi_n=(\phi,0,\dots,0)$ cumple todas las ecuaciones porque $\gamma(k)=\phi\,\gamma(k-1)$ para $k\ge1$: la fila $k$ da $\phi\,\gamma(k-1)=\gamma(k)$. Entonces $\hat X_{n+1}=\phi X_n$ para todo $n$ y $v_n=\gamma(0)-\phi\gamma(1)=\sigma^2$: con $\phi=0{,}8$ y $\sigma^2=1$, $\gamma(0)=2{,}7778$ y el error es $1$, un $36\,\%$ de $\gamma(0)$, sin importar cuántos valores se usen.

Resolver [(3.4)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-pred) por eliminación cuesta $n^3$ operaciones, pero la estructura de Toeplitz permite una recursión de orden $n^2$ que pasa de la solución de orden $n$ a la de $n+1$: el **algoritmo de Durbin-Levinson**. Aquí solo se nombra; su desarrollo es del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html). La figura muestra su tabla con el AR(2): la fila $n$ son los coeficientes con $n$ valores y la diagonal es la parcial.

*Diagrama: **Tabla triangular de Durbin-Levinson para el AR(2).** Filas: órdenes $n=1,\dots,5$; columnas: $\phi_{n1},\dots,\phi_{nn}$ y el error $v_n$. La diagonal (en morado) es $0{,}7143$; $0{,}3$ y ceros. A la derecha, cómo leer la tabla; la recursión que la llena es del cap. 10.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-6))

¿Cuándo hay una única solución? Siempre que $\Gamma_n$ sea invertible, y eso lo garantiza una hipótesis suave.

**Teorema 3.6** ($\Gamma_n$ es invertible). Si $\gamma(0)>0$ y $\gamma(h)\to0$ cuando $h\to\infty$, la matriz $\Gamma_n$ es invertible para todo $n\ge1$.

**Demostración · [Teorema 3.6](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-teo-invertible).** Por [(3.2)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-gram), $\Gamma_n$ es singular si y solo si existe $a\ne0$ con $\|\sum_ja_jX_j\|^2=0$, esto es, si $X_1,\dots,X_n$ son linealmente dependientes en $L^2$. $\Gamma_1=\gamma(0)>0$ no es singular. Supóngase que alguna $\Gamma_n$ lo fuera y sea $r\ge2$ el menor orden con $\Gamma_r$ singular. Entonces $X_1,\dots,X_{r-1}$ son independientes y $X_r=\sum_{j<r}a_jX_j$. Por estacionariedad, la misma relación vale desplazada: $X_{r+k}=\sum_{j<r}a_jX_{j+k}$, de modo que todo $X_t$ con $t\ge1$ está en $S=\operatorname{gen}\{X_1,\dots,X_{r-1}\}$ (por inducción sobre $t$). Para $t$ grande, $X_t=P_SX_t$ y la proyección sobre $S$ tiene coeficientes $b^{(t)}=\Gamma_{r-1}^{-1}(\gamma(t-1),\dots,\gamma(t-r+1))^\top$ (por el teorema anterior aplicado a $S$). Como $\gamma(h)\to0$, $b^{(t)}\to0$. Entonces $\gamma(0)=\|X_t\|^2=\|\sum_jb_j^{(t)}X_j\|^2\le\bigl(\sum_j|b_j^{(t)}|\bigr)^2\gamma(0)\to0$, lo que contradice $\gamma(0)>0$. $\blacksquare$

∎

Los procesos ARMA (autorregresivos de promedios móviles, *autoregressive moving average*) del curso cumplen $\gamma(h)\to0$. Una onda con amplitud aleatoria, en cambio, tiene $\Gamma_3$ singular (ejercicio 5): se predice sin error y el sistema tiene infinitas soluciones, aunque un solo predictor.

> **Laboratorio interactivo: Las ecuaciones de predicción paso a paso: elige una autocorrelación y mira la matriz de Toeplitz, su solución y el error de predicción**
>
> Eliges el proceso y el número $n$ de valores del pasado, apuestas si el último coeficiente $\phi_{nn}$ será cero, positivo o negativo y avanzas por los cinco pasos: la matriz $\Gamma_n$ (con sus diagonales coloreadas), el vector $\gamma_n$, la solución por eliminación (y la de Durbin-Levinson, que debe coincidir), el error $v_n$ y la comprobación de que el error es ortogonal a cada valor del pasado. ¿Para qué proceso el último coeficiente es cero? ¿Y con la demanda?
>
> Todo está en unidades de γ(0), así que la matriz tiene unos en la diagonal. Los tonos marcan el retardo |i − j|: las diagonales de una matriz de Toeplitz son constantes. Abajo, la tabla triangular de las soluciones de orden 1 a 6: la diagonal es la autocorrelación parcial.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-lab-3

**¿Toda lista de números es una autocovarianza?** No. Una función par $\gamma$ es la autocovarianza de un proceso estacionario solo si **todas** las matrices $\Gamma_n$ que arma son definidas no negativas (y la condición es también suficiente, como se enunció en el cap. 1). Si no lo son, las ecuaciones de predicción dan resultados absurdos. Con $\rho(1)=0{,}9$ y $\rho(h)=0$ para $h\ge2$ (a primera vista, «un MA(1) muy fuerte»), la matriz $\Gamma_3$ tiene valores propios $-0{,}2728$; $1$ y $2{,}2728$. Resolver con $n=2$ da $\phi_2=(4{,}737;\ -4{,}263)$ y

$$
v_2=1-0{,}9\cdot4{,}737-0\cdot(-4{,}263)=-3{,}263<0,
$$

un error cuadrático medio **negativo**, que no puede existir. Con la desigualdad [(3.2)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-gram): el vector propio del valor propio negativo da una combinación $\sum a_jX_j$ de varianza negativa.

*Diagrama: **La región de las autocorrelaciones válidas.** En el plano $(\rho(1),\rho(2))$, los pares para los que $\Gamma_3$ es definida no negativa son los que cumplen $\rho(2)\ge2\rho(1)^2-1$. Caen dentro la parábola del AR(1) y el AR(2) del capítulo; el segmento del MA(1), $\rho(2)=0$ con $|\rho(1)|\le0{,}5$; y quedan fuera la propuesta $(0{,}9;\ 0)$ y todo el rojo.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-8))

> **Laboratorio interactivo: Un contraejemplo: propón una autocovarianza que no es definida no negativa y mira la matriz de Toeplitz con un valor propio negativo y un error de predicción imposible**
>
> Con tres deslizadores (o tocando el plano) eliges $\rho(1)$, $\rho(2)$ y $\rho(3)$ y el laboratorio supone $\rho(h)=0$ para $h\ge4$, arma $\Gamma_n$ (con $n$ hasta 20), calcula el menor valor propio de cada $\Gamma_m$ y los errores $v_1,v_2,v_3$. El plano se pinta de verde donde la matriz es definida no negativa y de rojo donde no. ¿Hasta qué $\rho(1)$ llega un MA(1) con $\rho(2)=0$? Prueba $0{,}6$ con $n=4$ y con $n=20$: ¿qué orden basta para ver el límite verdadero? ¿Qué cambia en la frontera cuando mueves $\rho(3)$?
>
> Toca o arrastra en el plano para elegir ρ(1) y ρ(2) (o usa los deslizadores). Una lista de números es la autocovarianza de un proceso estacionario solo si todas las matrices de Toeplitz que arma son definidas no negativas. Se supone ρ(h) = 0 para h ≥ 4 y se prueba Γₙ hasta n = 20: un orden pequeño puede dejar pasar lo que uno grande rechaza. Con la propuesta roja aparece un valor propio negativo y un «error cuadrático» de predicción negativo, que no puede existir.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-lab-4

### Práctica (en la terminal): Resuelve con `scipy.linalg.solve_toeplitz` las ecuaciones de predicción de un AR(2) para órdenes 1 a 6 y compara con `statsmodels.tsa.stattools.pacf`

Vas a resolver el sistema de cada orden para el AR(2) del capítulo y a comparar el último coeficiente con la parcial teórica, la muestral de 2 000 valores simulados (semilla 2026) y la de la demanda. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así y baja los datos:

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

Si ya la tienes, solo entra en la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. En Python. Guarda este programa como `prediccion.py` en la carpeta.

```
"""Predicción lineal como proyección: las ecuaciones de predicción de un AR(2) con solve_toeplitz, comparadas con la autocorrelación parcial.
Uso: python prediccion.py   (en la carpeta series, con el entorno activado; escribe prediccion.png)"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_toeplitz
from statsmodels.tsa.arima_process import ArmaProcess
from statsmodels.tsa.stattools import pacf

from series import demanda

ar2 = ArmaProcess(np.array([1, -0.5, -0.3]), np.array([1]))   # Xt = 0,5 Xt-1 + 0,3 Xt-2 + Zt, con varianza 1
g = ar2.acovf(8)                                                # autocovarianzas teóricas gamma(0), ..., gamma(7)
print("gamma(0..3):", np.round(g[:4], 4))

print("\nOrden n: coeficientes de solve_toeplitz y error de predicción")
ultimo = []
for n in range(1, 7):
    phi = solve_toeplitz(g[:n], g[1:n + 1])     # resuelve Gamma_n phi = gamma_n sin armar la matriz entera
    v = g[0] - phi @ g[1:n + 1]
    ultimo.append(phi[-1])
    print(n, np.round(phi, 4) + 0.0, " error:", round(v, 4))

teorica = ar2.pacf(7)[1:7]                      # autocorrelación parcial teórica, retardos 1 a 6
print("\nÚltimo coeficiente de cada orden:", np.round(ultimo, 4) + 0.0)
print("pacf teórica (ArmaProcess):      ", np.round(teorica, 4) + 0.0)

rng = np.random.default_rng(2026)
x = ar2.generate_sample(nsample=2000, distrvs=rng.standard_normal, burnin=200)
muestral = pacf(x, nlags=6, method="ldb")[1:]   # Levinson-Durbin con la autocovarianza muestral (divisor n)
print("pacf muestral de 2000 valores:   ", np.round(muestral, 4), " banda ±", round(1.96 / np.sqrt(len(x)), 4))

w = np.diff(np.log(demanda().values))           # crecimiento mensual de la demanda
pd_ = pacf(w, nlags=14, method="ldb")[1:]
print("\nDemanda, parcial muestral 1 a 14:", np.round(pd_, 3), " banda ±", round(1.96 / np.sqrt(len(w)), 4))

fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
k = np.arange(1, 7)
ejes[0].bar(k - 0.2, ultimo, 0.4, label="solve_toeplitz (último coeficiente)")
ejes[0].bar(k + 0.2, muestral, 0.4, label="pacf muestral (n = 2000)")
ejes[0].axhline(0, color="gray", lw=0.7)
ejes[0].set_xlabel("orden n")
ejes[0].set_title("AR(2): la parcial se corta en 2")
ejes[0].legend()
b = 1.96 / np.sqrt(len(w))
ejes[1].bar(np.arange(1, 15), pd_)
ejes[1].axhline(b, color="red", ls="--", lw=1)
ejes[1].axhline(-b, color="red", ls="--", lw=1)
ejes[1].set_xlabel("retardo")
ejes[1].set_title("Demanda: crecimiento mensual")
plt.tight_layout()
plt.savefig("prediccion.png", dpi=120)
plt.show()
```

```
python prediccion.py
```

2. En R. Guarda este guion como `prediccion.R` y córrelo con `Rscript`, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador; solo usa `stats`, que viene con R, y lee la demanda de internet.

```
# Predicción lineal como proyección: ecuaciones de predicción de un AR(2) y autocorrelación parcial
phi <- c(0.5, 0.3)
rho <- ARMAacf(ar = phi, lag.max = 7)            # autocorrelaciones teóricas rho(0), ..., rho(7)
cat("Orden n: coeficientes de la solución de Gamma_n phi = gamma_n (en unidades de gamma(0))\n")
ultimo <- numeric(6)
for (n in 1:6) {
  G <- toeplitz(rho[1:n])
  sol <- solve(G, rho[2:(n + 1)])
  ultimo[n] <- sol[n]
  cat(n, ":", round(sol, 4) + 0, " error / gamma(0):", round(1 - sum(sol * rho[2:(n + 1)]), 4), "\n")
}
cat("\nÚltimo coeficiente de cada orden:", round(ultimo, 4) + 0, "\n")
cat("pacf teórica (ARMAacf):         ", round(ARMAacf(ar = phi, lag.max = 6, pacf = TRUE), 4) + 0, "\n")
set.seed(2026)
x <- arima.sim(list(ar = phi), n = 2000)
cat("pacf muestral de 2000 valores:  ", round(pacf(x, lag.max = 6, plot = FALSE)$acf[, 1, 1], 4), " banda +-", round(1.96 / sqrt(2000), 4), "\n")
d <- read.csv("https://aaramirez.github.io/mate-series-de-tiempo/datos/demanda.csv")
w <- diff(log(d$demanda))
cat("\nDemanda, parcial muestral 1 a 14:", round(pacf(w, lag.max = 14, plot = FALSE)$acf[, 1, 1], 3), " banda +-", round(1.96 / sqrt(length(w)), 4), "\n")
```

```
Rscript prediccion.R
```

**Qué observar:** los órdenes 3 a 6 repiten $(0{,}5;\ 0{,}3)$ seguidos de **ceros**, con error $1{,}0989$ para $n=1$ y exactamente $1$ después (en R, en unidades de $\gamma(0)$: $0{,}4898$ y $0{,}4457$); el último coeficiente de cada orden coincide con la parcial teórica; la muestral de 2 000 valores se acerca (Python: $0{,}7323$; $0{,}2605$ y después dentro de la banda $\pm0{,}0438$; R da otros decimales porque su generador de azar es otro); y la de la demanda sale de la banda $\pm0{,}1268$ en los retardos 1, 2, 3, 6, 7, 8, 9, 10 y 12.

## La función de autocorrelación parcial definida por proyecciones

> **Imagínalo así.** Dos compañeros se parecen en parte porque comparten al jefe. Para saber si se parecen **por sí mismos** se quita primero lo que toman del jefe y se compara lo que queda. La parcial quita así los valores de en medio.

La autocorrelación $\rho(h)$ **suma** todos los caminos entre $X_t$ y $X_{t-h}$. Un AR(1) con $\phi=0{,}8$ tiene $\rho(5)=0{,}33$ aunque $X_{t-5}$ solo influya a través de los cuatro valores intermedios. La **autocorrelación parcial** (*partial autocorrelation*) los quita.

**Definición 3.7** (autocorrelación parcial). Sea $\{X_t\}$ estacionario de media cero. Se define $\phi_{11}=\rho(1)$ y, para $h\ge2$,

$$
\phi_{hh}=\operatorname{corr}\bigl(X_{h+1}-P_MX_{h+1},\ X_1-P_MX_1\bigr),\qquad M=\operatorname{gen}\{X_2,\dots,X_h\},\tag{3.6}
$$

la correlación entre lo que **sobra** de $X_{h+1}$ y de $X_1$ después de proyectarlos sobre los $h-1$ valores que los separan. Por estacionariedad es la misma para dos valores cualesquiera a distancia $h$. (El curso escribe $\phi_{hh}$; otros textos la llaman $\alpha(h)$.)

La definición es geométrica; se calcula con las ecuaciones de predicción, gracias a este resultado.

**Teorema 3.8** (la parcial es el último coeficiente). Si $\Gamma_h$ es invertible, $\phi_{hh}$ definida por [(3.6)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-pacf) es el **último coeficiente** $\phi_{hh}$ del mejor predictor lineal $\hat X_{h+1}=\phi_{h1}X_h+\cdots+\phi_{hh}X_1$ de orden $h$. Además $v_h=v_{h-1}(1-\phi_{hh}^2)$.

**Demostración · [Teorema 3.8](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-teo-pacf).** Sean $M=\operatorname{gen}\{X_2,\dots,X_h\}$, $A=X_{h+1}-P_MX_{h+1}$ y $B=X_1-P_MX_1$. Como $H_h=M\oplus\operatorname{gen}\{B\}$ con $B\perp M$, el predictor de orden $h$ es $\hat X_{h+1}=P_MX_{h+1}+cB$ con $c=\langle X_{h+1},B\rangle/\|B\|^2$, y como $P_MX_{h+1}\in M$ es perpendicular a $B$, $c=\langle A,B\rangle/\|B\|^2$. El coeficiente de $X_1$ en $\hat X_{h+1}$ es $c$, porque $P_MX_{h+1}$ no contiene a $X_1$ y $B$ lo contiene con coeficiente 1 (la escritura es única porque $\Gamma_h$ es invertible). Falta ver que $\|A\|=\|B\|$ para que $c=\langle A,B\rangle/(\|A\|\|B\|)=\operatorname{corr}(A,B)$. Se tiene $A=X_{h+1}-\sum_{j=1}^{h-1}a_jX_{h+1-j}$ y $B=X_1-\sum_{j=1}^{h-1}b_jX_{1+j}$, donde $a$ y $b$ resuelven ambos $\Gamma_{h-1}a=\gamma_{h-1}$: el sistema de $a$ usa $\langle X_{h+1-j},X_{h+1-k}\rangle=\gamma(j-k)$ y $\langle X_{h+1},X_{h+1-k}\rangle=\gamma(k)$; el de $b$ usa $\langle X_{1+j},X_{1+k}\rangle=\gamma(j-k)$ y $\langle X_1,X_{1+k}\rangle=\gamma(k)$. Son el mismo sistema, luego $a=b$ y $\|A\|^2=\|B\|^2=\gamma(0)-a^\top\gamma_{h-1}=v_{h-1}$. Por último, $v_h=\|A-cB\|^2=\|A\|^2-2c\langle A,B\rangle+c^2\|B\|^2=v_{h-1}-2c^2v_{h-1}+c^2v_{h-1}=v_{h-1}(1-c^2)$, con $c=\phi_{hh}$. $\blacksquare$

∎

Consecuencias: $|\phi_{hh}|\le1$ porque $v_h\ge0$, y $v_n=\gamma(0)\prod_{k=1}^n(1-\phi_{kk}^2)$: **cada retardo reduce el error en el factor $1-\phi_{kk}^2$** (laboratorio 1). Con dos valores se resuelve a mano ($\det\Gamma_2=1-\rho(1)^2$ en unidades de $\gamma(0)$, y la regla de Cramer):

$$
\phi_{22}=\frac{\rho(2)-\rho(1)^2}{1-\rho(1)^2}.\tag{3.7}
$$

Con el AR(2): $(0{,}6571-0{,}7143^2)/(1-0{,}7143^2)=0{,}3000=\phi_2$. Si $\rho(2)=\rho(1)^2$ (el AR(1)) la parcial en 2 es cero.

> **Laboratorio interactivo: La autocorrelación parcial como la correlación que queda después de quitar los retardos intermedios**
>
> Se simulan 400 valores (semilla 2026, con botón para cambiarla) de un AR(1), AR(2), MA(1) o ARMA(1,1) que mueves con deslizadores. Para el retardo $h$ que elijas se ven dos dispersiones: $X_t$ contra $X_{t-h}$, con su correlación cruda, y lo que sobra de las dos después de quitar por mínimos cuadrados $X_{t-1},\dots,X_{t-h+1}$, cuya correlación es la parcial. Abajo, la parcial teórica de todos los retardos y la muestral. ¿Para qué retardo se hunde la correlación al quitar los intermedios en un AR(2)? ¿Se anula alguna vez la parcial de un MA(1)?
>
> Izquierda: la correlación «cruda» entre Xₜ y Xₜ₋ₕ incluye lo que se transmite por los retardos de en medio. Centro: se quita con mínimos cuadrados el efecto de Xₜ₋₁,…,Xₜ₋ₕ₊₁ sobre cada uno de los dos extremos; la correlación de lo que sobra es la autocorrelación parcial. Abajo, la teórica y la muestral de todos los retardos.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-lab-2

**Cuándo se corta.** La parcial de un AR(p) se anula después del retardo $p$, y por eso sirve para elegir el orden. Hace falta que $Z_t$ esté **no correlacionada con los valores pasados** $X_s$, $s<t$, lo que se cumple para la solución causal $X_s=\sum_j\psi_jZ_{s-j}$ (la construye el [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html)): $\langle Z_t,X_s\rangle=\sum_j\psi_j\langle Z_t,Z_{s-j}\rangle=0$ si $s<t$, por la continuidad del producto escalar.

**Teorema 3.9** (la parcial de un AR(p) se anula después de $p$). Sea $X_t=\phi_1X_{t-1}+\cdots+\phi_pX_{t-p}+Z_t$ un AR(p) causal, con $\phi_p\ne0$ y $Z_t\perp X_s$ para $s<t$. Entonces $\phi_{pp}=\phi_p$ y $\phi_{hh}=0$ para todo $h>p$.

**Demostración · [Teorema 3.9](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-teo-corte).** Sea $n\ge p$ y el candidato $\phi_n=(\phi_1,\dots,\phi_p,0,\dots,0)$, es decir $\tilde X_{n+1}=\phi_1X_n+\cdots+\phi_pX_{n+1-p}\in H_n$. El error es $X_{n+1}-\tilde X_{n+1}=Z_{n+1}$, que por hipótesis es ortogonal a $X_1,\dots,X_n$, así que es ortogonal a todo $H_n$. Por la caracterización del teorema de la proyección, $\tilde X_{n+1}$ es el mejor predictor lineal, y por unicidad de los coeficientes $\phi_{nj}=\phi_j$ para $j\le p$ y $\phi_{nj}=0$ para $j>p$. En particular, para $n=p$ el último coeficiente es $\phi_{pp}=\phi_p$, y para $n=h>p$ el último es $\phi_{hh}=0$. $\blacksquare$

∎

Con el AR(2) del capítulo, la parcial es $0{,}7143$; $0{,}3$ y ceros: en el retardo 2 vale $\phi_2$, y por eso la tabla de Durbin-Levinson termina en cero. **El otro lado** es el de las medias móviles. Un MA(1) con $\theta=0{,}5$ tiene $\rho(1)=0{,}4$ y su autocorrelación se corta en 1, pero su parcial **no se anula** nunca: $\phi_{hh}=-(-\theta)^h(1-\theta^2)/(1-\theta^{2h+2})$ da $0{,}4$; $-0{,}1905$; $0{,}0941$; $-0{,}0469$…, alternando de signo y decayendo (se demuestra en el [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html)). Los dos modelos son espejos: el AR se corta en la parcial y decae en la autocorrelación; el MA, al revés.

*Diagrama: **Tres autocorrelaciones parciales.** Teórica del AR(2) (se corta en 2) y del MA(1) con $\theta=0{,}5$ (alterna y decae) y muestral del crecimiento mensual de la demanda con las bandas $\pm1{,}96/\sqrt n=\pm0{,}1268$ del cap. 1: salen de la banda los retardos 1, 2, 3, 6, 7, 8, 9, 10 y 12.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-7))

**La parcial muestral.** Se estima poniendo $\hat\gamma$ (divisor $n$, cap. 1) en las ecuaciones de predicción y resolviendo con Durbin-Levinson: $\hat\phi_{hh}$ es el último coeficiente de orden $h$. Como $\hat\Gamma_h$ es definida no negativa (cap. 1) y, para datos no constantes, invertible (ejercicio 8), el cálculo nunca falla. Si el proceso es un AR(p), los $\hat\phi_{hh}$ con $h>p$ son aproximadamente $N(0,1/n)$ (Quenouille, sin demostración): las bandas $\pm1{,}96/\sqrt n$ sirven para decidir dónde se corta. Con la demanda, $w_t=\nabla\log y_t$:

| retardo $h$ | $\hat\phi_{hh}$ | error $v_h/\hat\gamma(0)$ |
|---|---|---|
| 1 | $0{,}533$ | $71{,}6\,\%$ |
| 2 | $-0{,}328$ | $63{,}9\,\%$ |
| 3 | $-0{,}368$ | $55{,}2\,\%$ |
| 6 | $-0{,}222$ | $52{,}4\,\%$ |
| 8 | $-0{,}569$ | $29{,}1\,\%$ |
| 12 | $0{,}319$ | $20{,}2\,\%$ |

Con un mes del pasado quedan sin explicar el $71{,}6\,\%$ de la varianza; con tres, el $55{,}2\,\%$; con ocho, el $29{,}1\,\%$ (el retardo 8 trae el mayor $|\hat\phi_{hh}|=0{,}569$: el patrón anual fijo empieza a quedar capturado); con doce, el $20{,}2\,\%$. Que la parcial no se corte indica que esa serie, sin modelar su estación, no es un AR de orden bajo: el [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html) lo resuelve.

## Convergencia en media cuadrática de sumas infinitas

> **Imagínalo así.** $1+\tfrac12+\tfrac13+\cdots$ crece sin límite aunque cada término tienda a cero. Con ruido importa la **energía**, el cuadrado: si las energías suman un número finito, la suma de ruidos se estabiliza.

Los modelos del curso escriben $X_t=\sum_{j=0}^\infty\psi_jZ_{t-j}$. Hay que decir en qué sentido existe esa suma: no es una serie de números.

**Proposición 3.10** (series de ruido blanco en $L^2$). Sea $\{Z_t\}\sim\mathrm{RB}(0,\sigma^2)$ y $\{\psi_j\}$ reales. Si $\sum_{j=0}^\infty\psi_j^2<\infty$, las sumas parciales $S_n=\sum_{j=0}^n\psi_jZ_{t-j}$ convergen en media cuadrática a una variable $X_t\in L^2$ con $E(X_t)=0$ y $\operatorname{Var}X_t=\sigma^2\sum_{j=0}^\infty\psi_j^2$. Si $\sum_j\psi_j^2=\infty$, $\|S_n\|\to\infty$ y no hay límite en $L^2$.

**Demostración · [Proposición 3.10](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-prop-serie).** Para $m<n$, $S_n-S_m=\sum_{j=m+1}^n\psi_jZ_{t-j}$ es una suma de variables **no correlacionadas**, y por Pitágoras $\|S_n-S_m\|^2=\sigma^2\sum_{j=m+1}^n\psi_j^2$. Como la serie $\sum\psi_j^2$ converge, sus colas tienden a cero: $\sup_{n>m}\|S_n-S_m\|^2\to0$ cuando $m\to\infty$. Es decir, $(S_n)$ es una sucesión de Cauchy y, por la completitud de $L^2$ (teorema de Riesz-Fischer), converge a un $X_t\in L^2$. Por la continuidad del producto escalar, $E(X_t)=\lim E(S_n)=0$ y $\|X_t\|^2=\lim\|S_n\|^2=\lim\sigma^2\sum_{j\le n}\psi_j^2$. Si la serie de cuadrados diverge, $\|S_n\|^2=\sigma^2\sum_{j\le n}\psi_j^2\to\infty$ y una sucesión convergente tiene norma acotada. $\blacksquare$

∎

La condición es sobre los **cuadrados**. En la figura, los pesos $\psi_j=1/(j+1)$ y $\psi_j=1/\sqrt{j+1}$ tienden ambos a cero, pero con el primero $\sum\psi_j^2=\pi^2/6=1{,}6449$ y la suma converge, y con el segundo $\sum\psi_j^2$ es la serie armónica y $\|S_n\|^2=\sigma^2(1+\tfrac12+\cdots+\tfrac1{n+1})$ sube sin parar: $3{,}02$ con $n=10$, $5{,}20$ con $n=100$ y $7{,}49$ con $n=1\,000$.

*Diagrama: **Tres sumas de ruido.** La norma al cuadrado de las sumas parciales, en unidades de $\sigma^2$, para $\psi_j=0{,}8^j$ (converge a $1/(1-0{,}8^2)=2{,}7778$, el AR(1)), $\psi_j=1/(j+1)$ (converge a $1{,}6449$) y $\psi_j=1/\sqrt{j+1}$ (no converge, aunque $\psi_j\to0$).* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-9))

Si los pesos son sumables en valor absoluto, $\sum|\psi_j|<\infty$ (una condición más fuerte, porque $\sum\psi_j^2\le(\sum|\psi_j|)^2$), la suma converge aplicada a **cualquier** proceso estacionario, no solo a ruido blanco:

**Proposición 3.11** (un filtro absolutamente sumable converge en $L^2$). Si $\{X_t\}$ es estacionario de media cero y $\sum_j|\psi_j|<\infty$, entonces $\sum_{j=0}^n\psi_jX_{t-j}$ converge en media cuadrática cuando $n\to\infty$.

**Demostración · [Proposición 3.11](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#st03-prop-filtro).** Para $m<n$, por la desigualdad triangular, $\bigl\|\sum_{j=m+1}^n\psi_jX_{t-j}\bigr\|\le\sum_{j=m+1}^n|\psi_j|\,\|X_{t-j}\|=\sqrt{\gamma(0)}\sum_{j=m+1}^n|\psi_j|\to0$. La sucesión es de Cauchy y converge por completitud. $\blacksquare$

∎

**Qué se gana.** Por la continuidad del producto escalar se calcula **término a término**: $\gamma(h)=\sigma^2\sum_j\psi_j\psi_{j+h}$ (se demuestra en el [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html)). Y el predictor con **pasado infinito** existe: $\overline H_n$ es cerrado, así que $P_{\overline H_n}X_{n+1}$ es el límite en $L^2$ de los predictores con los últimos $k$ valores cuando $k\to\infty$. La varianza de ese error, la **innovación**, es el piso de toda predicción (la línea de «mínimo posible» del laboratorio 1).

## El teorema de descomposición de Wold (enunciado)

> **Imagínalo así.** Un parte del tiempo se divide en lo que **ya estaba escrito** (el sol sale y se pone a su hora) y lo que **llegó de sorpresa** hoy. La sorpresa no se podía predecir; lo escrito se predice sin error con todo el pasado.

Sea $\{X_t\}$ estacionario de media cero y $\overline H_{t}$ la clausura de $\operatorname{gen}\{X_s:s\le t\}$. La **innovación** (*innovation*) de $X_t$ es el error de predecirlo con **todo** su pasado, $Z_t=X_t-P_{\overline H_{t-1}}X_t$, y $\sigma^2=E(Z_t^2)$ no depende de $t$. El proceso es **no determinista** (*non-deterministic*) si $\sigma^2>0$.

**Teorema 3.12** (descomposición de Wold (enunciado)). Si $\{X_t\}$ es estacionario de media cero y no determinista ($\sigma^2>0$), entonces

$$
X_t=\sum_{j=0}^\infty\psi_jZ_{t-j}+V_t ,\tag{3.8}
$$

donde: (i) $\psi_0=1$ y $\sum_j\psi_j^2<\infty$; (ii) $Z_t=X_t-P_{\overline H_{t-1}}X_t$ es $\mathrm{RB}(0,\sigma^2)$ y $Z_t\in\overline H_t$; (iii) $E(Z_sV_t)=0$ para todo $s,t$; (iv) $V_t\in\bigcap_s\overline H_s$ es **determinista**: se predice sin error desde el pasado infinito. La descomposición es única.

La demostración está en Brockwell y Davis; aquí la idea. Las innovaciones $Z_s$, $s\le t$, son ortogonales y generan un subespacio de $\overline H_t$; el coeficiente de $Z_{t-j}$ al proyectar $X_t$ es $\psi_j=\langle X_t,Z_{t-j}\rangle/\sigma^2$, con $\sigma^2\sum_j\psi_j^2\le\gamma(0)$ por la desigualdad de Bessel. Lo que sobra, $V_t$, vive en $\bigcap_s\overline H_s$: la parte determinista.

*Diagrama: **Wold en un vistazo.** Todo proceso estacionario no determinista es una media móvil causal de sus propias innovaciones más una parte que el pasado infinito predice sin error. Tres casos: un AR(1) (solo la primera parte, $\psi_j=0{,}8^j$), una onda con amplitud aleatoria (solo la segunda, $X_t=2\cos\lambda\,X_{t-1}-X_{t-2}$) y la suma de los dos.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#03-diagrama-10))

**Lo que dice.** Todo proceso estacionario **se parece** a un $\mathrm{MA}(\infty)$, con pesos $\psi_j$ que son la respuesta a una sorpresa unitaria. Por eso los modelos del curso son filtros de ruido blanco y bastan pocos parámetros: si $\sum\psi_jz^j$ se aproxima por un cociente de polinomios $\theta(z)/\phi(z)$, se obtiene un **ARMA**, el tema de los caps. [4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) y [5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html). Y la varianza de la innovación es el **piso** de la predicción: $v_n\downarrow\sigma^2$ cuando $n\to\infty$ (en el AR(1), $v_n=\sigma^2$ desde $n=1$; en el MA(1) con $\theta=0{,}5$, $v_1=1{,}05$, $v_2=1{,}0119$ y así hacia $\sigma^2=1$, mientras $\gamma(0)=1{,}25$).

**Lo que no dice.** Primero, $Z_t$ es el error de la mejor predicción **lineal**: no correlacionado, no necesariamente independiente (la volatilidad cambiante de un ARCH, *autoregressive conditional heteroskedasticity* (heterocedasticidad condicional autorregresiva), se estudia en [Finanzas cuantitativas](https://aaramirez.github.io/finanzas-cuantitativas/temario.html)). Segundo, $V_t$ puede no ser trivial: una componente periódica con amplitud aleatoria es determinista. Tercero, Wold supone estacionariedad: tendencia y estación se tratan antes (cap. 2) o con diferencias ([cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html)). En el [cap. 6](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html) la parte determinista aparecerá como líneas del espectro.

> **En la práctica.** **Dónde vive la predicción lineal.** `scipy.linalg.solve_toeplitz` resuelve las ecuaciones de predicción con la recursión de Levinson; `statsmodels.tsa.stattools.pacf` y, en R, `stats::pacf` y `ARMAacf` calculan la parcial. El filtro de Kalman del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) y el algoritmo de innovaciones del [cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html) son la misma proyección hecha de forma recursiva. Fuera de las series, es la base del filtro de Wiener y Kolmogorov (Kolmogorov, 1941; Wiener, 1949) y de los códecs de voz de la familia CELP (*code-excited linear prediction*, predicción lineal excitada por código), que usan un predictor lineal de orden 10 a 16 por trama de unos 20 ms. Precaución: el predictor lineal solo usa medias y covarianzas y no captura dependencias no lineales como la de $Y=X^2$.

## Ejercicios

**Ejercicio 3.1** ★☆☆. Un AR(1) con $\phi=0{,}8$ y $\sigma^2=1$ tiene $\gamma(0)=2{,}7778$, $\gamma(1)=2{,}2222$ y $\gamma(2)=1{,}7778$. Resuelve las ecuaciones de predicción con $n=2$ y da el predictor y su error. ¿Qué pasa con el segundo coeficiente?

**Pista.** El sistema es $\begin{pmatrix}\gamma(0)&\gamma(1)\\\gamma(1)&\gamma(0)\end{pmatrix}\phi=(\gamma(1),\gamma(2))^\top$. Prueba directamente con $\phi=(0{,}8;\ 0)$.

**Solución.** Con $\phi=(0{,}8;\ 0)$: fila 1, $2{,}7778\cdot0{,}8=2{,}2222=\gamma(1)$ ✓; fila 2, $2{,}2222\cdot0{,}8=1{,}7778=\gamma(2)$ ✓. La matriz es invertible, así que esa es la solución única: $\hat X_3=0{,}8X_2$, con el segundo coeficiente **cero** (la parcial $\phi_{22}$ de un AR(1) es nula). El error es $v_2=\gamma(0)-0{,}8\gamma(1)=2{,}7778-1{,}7778=1=\sigma^2$.

**Ejercicio 3.2** ★☆☆. Un proceso tiene $\rho(1)=0{,}5$ y $\rho(h)=0$ para $h\ge2$ (un MA(1) con $\theta=1$). Calcula $\phi_{11}$, $\phi_{22}$ y los errores $v_1/\gamma(0)$ y $v_2/\gamma(0)$.

**Pista.** Usa $\phi_{11}=\rho(1)$ y la fórmula [(3.7)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-phi22) con $\rho(2)=0$. El error es $v_n=v_{n-1}(1-\phi_{nn}^2)$ con $v_0=\gamma(0)$.

**Solución.** $\phi_{11}=0{,}5$ y $\phi_{22}=(0-0{,}25)/(1-0{,}25)=-1/3$. Los errores: $v_1/\gamma(0)=1-0{,}25=0{,}75$ y $v_2/\gamma(0)=0{,}75(1-1/9)=2/3=0{,}6667$. El predictor de orden 2 es $\hat X_3=\tfrac23X_2-\tfrac13X_1$.

**Ejercicio 3.3** ★★☆. Demuestra que $v_n$ es no creciente en $n$ y que $v_n=\gamma(0)\prod_{k=1}^n(1-\phi_{kk}^2)$. ¿Cuándo es $v_n=v_{n-1}$?

**Pista.** Los subespacios $H_n$ están anidados: $H_{n-1}\subset H_n$. Para el producto, aplica $v_h=v_{h-1}(1-\phi_{hh}^2)$ repetidamente.

**Solución.** Como $H_{n-1}\subset H_n$ (y por estacionariedad el problema de predecir $X_{n+1}$ con $X_2,\dots,X_n$ equivale al de predecir $X_n$ con $X_1,\dots,X_{n-1}$), el mínimo sobre un subespacio mayor no puede ser mayor: $v_n\le v_{n-1}$. También sale de $v_n=v_{n-1}(1-\phi_{nn}^2)$ con $\phi_{nn}^2\ge0$. Aplicando la fórmula desde $v_0=\gamma(0)$ queda el producto. $v_n=v_{n-1}$ si y solo si $\phi_{nn}=0$: el valor más lejano no aporta información lineal nueva.

**Ejercicio 3.4** ★★☆. Sea $X\sim N(0,1)$ e $Y=X^2$. Halla el mejor predictor lineal de $Y$ (con constante) basado en $X$ y su error cuadrático medio. Compáralo con el de la esperanza condicional.

**Pista.** Recuerda $E(X)=E(X^3)=0$, $E(X^2)=1$ y $E(X^4)=3$.

**Solución.** El mejor predictor $a+bX$ cumple $b=\operatorname{Cov}(X,Y)/\operatorname{Var}X=E(X^3)=0$ y $a=E(Y)=1$: predice la constante $1$. Su ECM es $\operatorname{Var}(Y)=E(X^4)-1=2$. La esperanza condicional es $E(Y\mid X)=X^2=Y$, con error $0$. El predictor lineal no sabe nada de $Y$ a partir de $X$, aunque $Y$ es función exacta de $X$: **no correlacionadas no es independientes**.

**Ejercicio 3.5** ★★☆. Sea $X_t=A\cos\lambda t+B\sin\lambda t$ con $A$ y $B$ no correlacionadas, de media 0 y varianza $\sigma^2$. Demuestra que $X_t=2\cos\lambda\,X_{t-1}-X_{t-2}$ y deduce que el error de predicción a un paso con dos valores es cero. ¿Es invertible $\Gamma_3$?

**Pista.** Usa la identidad $\cos(\lambda t)+\cos(\lambda(t-2))=2\cos\lambda\,\cos(\lambda(t-1))$ y la análoga con el seno.

**Solución.** Con $\cos(a+b)+\cos(a-b)=2\cos a\cos b$ y $a=\lambda(t-1)$, $b=\lambda$: $\cos\lambda t+\cos\lambda(t-2)=2\cos\lambda\cos\lambda(t-1)$, y lo mismo con el seno. Multiplicando por $A$ y $B$ y sumando, $X_t+X_{t-2}=2\cos\lambda\,X_{t-1}$. Entonces $X_3$ está en $\operatorname{gen}\{X_1,X_2\}$ y $\hat X_3=X_3$, con $v_2=0$. Además $X_1,X_2,X_3$ son linealmente dependientes, así que $\Gamma_3$ es **singular** (su determinante es cero). Es un proceso determinista y $\gamma(h)=\sigma^2\cos\lambda h$ no tiende a cero.

**Ejercicio 3.6** ★★★. Demuestra que si $\gamma(0)=1$, $\gamma(\pm1)=\rho$ y $\gamma(h)=0$ para $|h|\ge2$ es la autocovarianza de un proceso estacionario, entonces $|\rho|\le\tfrac12$.

**Pista.** Calcula $a^\top\Gamma_na$ para $a=(1,1,\dots,1)$ y para $a=(1,-1,1,\dots)$, y haz $n\to\infty$.

**Solución.** $\Gamma_n$ es tridiagonal con unos en la diagonal y $\rho$ a los lados. Con $a=(1,\dots,1)$, $a^\top\Gamma_na=n+2(n-1)\rho\ge0$, es decir, $\rho\ge-n/(2(n-1))\to-\tfrac12$. Con $a=(1,-1,1,\dots)$, $a^\top\Gamma_na=n-2(n-1)\rho\ge0$ y $\rho\le n/(2(n-1))\to\tfrac12$. Como debe valer para todo $n$, $|\rho|\le\tfrac12$. (Es la cota de un MA(1): $\rho(1)=\theta/(1+\theta^2)\le\tfrac12$ con igualdad en $\theta=\pm1$.) Con $\rho=0{,}9$ el criterio falla desde $n=3$.

**Ejercicio 3.7** ★★★. Sea $\{Z_t\}\sim\mathrm{RB}(0,\sigma^2)$ y $\psi_j=1/(j+1)$. Demuestra que $\sum_j\psi_jZ_{t-j}$ converge en $L^2$. Después toma el proceso constante $X_t=X$ para todo $t$ (estacionario, con $\operatorname{Var}X=1$) y los mismos pesos: ¿converge $\sum_j\psi_jX_{t-j}$? ¿Qué hipótesis de la proposición del filtro falla?

**Pista.** Para el primero, $\sum1/(j+1)^2<\infty$. Para el segundo, $\sum_{j\le n}\psi_jX=X\sum_{j\le n}1/(j+1)$.

**Solución.** Con ruido blanco, $\sum_j\psi_j^2=\sum1/(j+1)^2=\pi^2/6<\infty$ y converge por la proposición de series. Con $X_t=X$, $\sum_{j\le n}\psi_jX=X\,H_{n+1}$, donde $H_{n+1}=\sum_{j\le n}1/(j+1)$ es la serie armónica, que diverge, y $\|XH_{n+1}\|=H_{n+1}\to\infty$: no converge. Falla la hipótesis $\sum|\psi_j|<\infty$ de la proposición del filtro ($\sum1/(j+1)=\infty$).

**Ejercicio 3.8** ★★★. Demuestra que si $x_1,\dots,x_n$ no son todos iguales, la matriz $\hat\Gamma_k=[\hat\gamma(i-j)]$ con $\hat\gamma(h)=\frac1n\sum_{t=1}^{n-|h|}(x_{t+|h|}-\bar x)(x_t-\bar x)$ es invertible para todo $k\le n$.

**Pista.** Con $d_t=x_t-\bar x$ (y $d_t=0$ fuera de $1\le t\le n$), $a^\top\hat\Gamma_ka=\frac1n\sum_{t=-\infty}^{\infty}\bigl(\sum_{j=1}^ka_jd_{t-j}\bigr)^2$. ¿Cuándo es cero?

**Solución.** Con ceros fuera de $1..n$ el estimador con divisor $n$ es $\hat\gamma(h)=\frac1n\sum_td_td_{t+|h|}$ sobre todos los enteros, y desarrollando el cuadrado, $a^\top\hat\Gamma_ka=\frac1n\sum_t\bigl(\sum_{j=1}^ka_jd_{t-j}\bigr)^2$. Si es cero, la convolución de $a$ con $d$ es idénticamente cero. Pero si $j_0$ es el menor índice con $a_{j_0}\ne0$ y $t_0$ el menor con $d_{t_0}\ne0$ (existe porque los datos no son todos iguales), el término $t=t_0+j_0$ de la convolución es $a_{j_0}d_{t_0}\ne0$, contradicción. Luego $a^\top\hat\Gamma_ka>0$ para $a\ne0$ y la matriz es definida positiva, en particular invertible.

**Ejercicio 3.9** ★★☆. Con la demanda, $w_t=\nabla\log y_t$: calcula con Python la fracción de varianza que queda sin explicar al predecir $w_{t+1}$ con 1 valor y con 12 valores del pasado, y la parcial en el retardo 12. Confirma los números de la tabla de la sección 4.

**Pista.** Usa `acf(w, nlags=12, fft=False)` y `solve_toeplitz(r[:n], r[1:n+1])` con $n=1$ y $n=12$; el error en unidades de $\hat\gamma(0)$ es $1-\phi\cdot r$.

**Solución.** Con `r = acf(w, nlags=12, fft=False)` y `phi = solve_toeplitz(r[:n], r[1:n+1])`, el error es `1 - phi @ r[1:n+1]`: para $n=1$ sale $1-0{,}533^2=0{,}7159$ ($71{,}6\,\%$), y para $n=12$, $0{,}2025$ ($20{,}2\,\%$). El último coeficiente de `phi` para $n=12$ es $\hat\phi_{12,12}=0{,}319$, igual al de `pacf(w, nlags=12, method="ldb")[12]`. Con el año anterior se explica cerca del $80\,\%$ de la varianza.

**Ejercicio 3.10** ★☆☆. Con $\rho(1)=0{,}7143$ y $\rho(2)=0{,}6571$ (el AR(2) del capítulo), calcula $\phi_{22}$ con [(3.7)](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html#eq:st03-phi22) y compáralo con $\phi_2$. ¿Por qué coinciden?

**Pista.** $\phi_{22}=(\rho(2)-\rho(1)^2)/(1-\rho(1)^2)$.

**Solución.** $\rho(1)^2=0{,}5102$, así que $\phi_{22}=(0{,}6571-0{,}5102)/(1-0{,}5102)=0{,}1469/0{,}4898=0{,}3000=\phi_2$. Coinciden porque para un AR(p) el último coeficiente de orden $p$ es $\phi_p$ (teorema de la parcial de un AR).

## Con la IA

### Prompt para la IA: Explícame la proyección

```
Te paso las autocovarianzas $\gamma(0),\dots,\gamma(4)$ de un proceso estacionario. Plantea las ecuaciones de predicción con $n=3$, resuélvelas, calcula el error $v_3$ y las parciales $\phi_{11},\phi_{22},\phi_{33}$, y comprueba a mano que el error es ortogonal a cada valor del pasado. Después dime cuántos retardos conviene usar y por qué, y qué número de la lista haría que la matriz de Toeplitz dejara de ser definida no negativa.
```

## La idea clave

Las variables de varianza finita forman un espacio de Hilbert $L^2$ donde la covarianza es el producto escalar. El mejor predictor lineal de $X_{n+1}$ es su proyección sobre el espacio generado por lo observado, y se caracteriza por una condición: el error es ortogonal a todo el pasado. De ahí salen las ecuaciones de predicción $\Gamma_n\phi_n=\gamma_n$ con su matriz de Toeplitz, el error $v_n=\gamma(0)-\phi_n^\top\gamma_n$, y la autocorrelación parcial como el último coeficiente (en el AR(2): $0{,}7143$; $0{,}3$ y ceros). Las sumas de ruido convergen en media cuadrática si los pesos son de cuadrado sumable, y Wold dice que todo proceso estacionario es una media móvil de sus innovaciones más una parte determinista.

*Predecir linealmente es proyectar sobre el pasado: el error de predicción es ortogonal a todo lo que se observó.*

## Pruébate

### Pruébate

- **¿Por qué «no correlacionadas» es «perpendiculares» en $L^2$?**
  Respuesta: Porque con media cero el producto escalar $E(XY)$ es la covarianza; es cero exactamente cuando el ángulo entre las dos variables es recto.
- **¿Qué condición fija los coeficientes del mejor predictor lineal?**
  Respuesta: Que el error sea ortogonal a cada valor usado: $E[(X_{n+1}-\hat X_{n+1})X_{n+1-k}]=0$ para $k=1,\dots,n$, que son las ecuaciones $\Gamma_n\phi_n=\gamma_n$.
- **Con $\rho(1)=0{,}9$ y $\rho(h)=0$ para $h\ge2$, ¿qué sale mal y por qué?**
  Respuesta: $\Gamma_3$ tiene un valor propio negativo ($-0{,}2728$) y el error de predicción sale $-3{,}263$: esa lista no es la autocovarianza de ningún proceso estacionario.
- **¿Qué dice la parcial en el retardo $h$ y cómo se relaciona con el predictor?**
  Respuesta: Es la correlación de lo que sobra de $X_{h+1}$ y de $X_1$ tras quitar los valores intermedios, y es igual al último coeficiente $\phi_{hh}$ del predictor de orden $h$; cada retardo multiplica el error por $1-\phi_{hh}^2$.
- **¿Por qué la parcial de un AR(2) con $\phi_2\ne0$ se anula desde el retardo 3?**
  Respuesta: Porque el predictor con los dos últimos valores deja un error $Z_{n+1}$ ortogonal a todo el pasado, así que ya es el mejor y los coeficientes de los retardos más lejanos son cero.
- **¿Converge $\sum\psi_jZ_{t-j}$ en media cuadrática con $\psi_j=1/\sqrt{j+1}$?**
  Respuesta: No: $\psi_j\to0$ pero $\sum\psi_j^2$ es la serie armónica y diverge; la norma de las sumas parciales crece sin cota.
- **¿Qué dice el teorema de Wold?**
  Respuesta: Que un proceso estacionario no determinista es una media móvil causal de sus innovaciones (los errores de predecir con todo el pasado) más una parte determinista no correlacionada con ellas.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el filtro de Wiener y en qué se parece a las ecuaciones de predicción de este capítulo?
   Pista: busca «Wiener-Hopf equations linear prediction» y «Wiener-Kolmogorov filter».
2. ¿Cuándo el mejor predictor lineal coincide con la esperanza condicional?
   Pista: busca «best linear predictor conditional expectation Gaussian process».
3. ¿Qué relaciona la varianza de la innovación $\sigma^2$ con el espectro del proceso (fórmula de Kolmogorov-Szegő)?
   Pista: busca «Kolmogorov Szegő formula prediction error variance spectral density».
4. ¿Cuándo un modelo no lineal de aprendizaje automático supera al predictor lineal en una serie?
   Pista: busca «nonlinear vs linear forecasting time series benchmark».

## Para saber más

### Para saber más

- [Hilbert space](https://en.wikipedia.org/wiki/Hilbert_space) · definición, ejemplos y teorema de la proyección, en inglés
- [Wold's theorem](https://en.wikipedia.org/wiki/Wold%27s_theorem) · enunciado y contexto de la descomposición, en inglés
- [Partial autocorrelation function](https://en.wikipedia.org/wiki/Partial_autocorrelation_function) · definición y cálculo, en inglés
- [Toeplitz matrix](https://en.wikipedia.org/wiki/Toeplitz_matrix) · propiedades y algoritmos, en inglés
- [Levinson recursion](https://en.wikipedia.org/wiki/Levinson_recursion) · el algoritmo de Durbin-Levinson, en inglés
- [scipy.linalg.solve_toeplitz](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.solve_toeplitz.html) · la función de la práctica
- [statsmodels pacf](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.pacf.html) · los métodos de cálculo de la parcial
- [ArmaProcess](https://www.statsmodels.org/stable/generated/statsmodels.tsa.arima_process.ArmaProcess.html) · autocovarianzas, parcial y simulación teóricas
- [ARMAacf](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ARMAacf.html) · el equivalente en R

---

# Procesos lineales, autorregresivos y de promedios móviles

*Una serie con memoria se puede construir de dos maneras a partir del ruido blanco: sumando ruidos pasados con pesos (un promedio móvil, MA) o haciendo que cada valor dependa de los valores pasados de la propia serie (un autorregresivo, AR). Este capítulo demuestra lo que distingue a las dos familias: la autocorrelación de un MA(q) vale exactamente cero después del retardo q; la de un AR causal decae como una combinación de exponenciales, y la autocorrelación parcial hace el papel contrario. Para llegar ahí se demuestra la autocovarianza de un proceso lineal, la solución causal del AR(1) y qué pasa cuando el coeficiente llega a 1, y se repasan las ecuaciones en diferencias, cuyas raíces dicen si la memoria se apaga sin signo, alternando o con una oscilación amortiguada. Al final se miran las dos huellas en una serie real: el resto de la descomposición de la demanda de electricidad.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) se vio que el ruido blanco no tiene nada que predecir, y en el [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html) que predecir bien es proyectar sobre el pasado. Falta fabricar procesos con memoria **a propósito**, para tener modelos con los que comparar una serie real. La receta es una sola: tomar ruido blanco (*white noise*, RB) y pasarlo por un **filtro lineal** (*linear filter*). Lo que cambia entre las dos grandes familias es dónde se pone la memoria. En un **promedio móvil** (*moving average*, MA) el valor de hoy es una mezcla de los ruidos de hoy y de los últimos instantes. En un **autorregresivo** (*autoregressive*, AR) el valor de hoy es una fracción del valor de ayer más un ruido nuevo. A lo largo del capítulo, $\{Z_t\}$ es ruido blanco, $Z_t\sim\mathrm{RB}(0,\sigma^2)$, y los procesos tienen media cero (a una serie con media $\mu$ se le resta $\mu$). El [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html) junta las dos familias en el ARMA (*autoregressive moving average*, autorregresivo de promedios móviles).

*Diagrama: **El filtro lineal como caja negra.** A la izquierda entra ruido blanco; la caja multiplica el ruido de hace $j$ instantes por un peso $\psi_j$ y suma; a la derecha sale la serie con memoria. Tres filtros: el ruido mismo ($\psi_0=1$), un promedio móvil ($1;\ 0{,}8;\ 0{,}5$) y pesos que decaen como $0{,}8^j$ (un AR(1)). Debajo, el valor de la salida en un instante: la suma de las entradas pasadas, cada una por su peso.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-1))

## Procesos lineales generales y los filtros lineales

> **Imagínalo así.** Una sala con eco convierte aplausos sueltos en un sonido que dura. Lo que se oye ahora es la suma de todos los aplausos anteriores, cada uno atenuado según su antigüedad: el aplauso de hace un instante pesa mucho, el de hace diez casi nada. Los pesos son la «memoria de la sala»; los aplausos, el ruido blanco.

**Definición 4.1** (proceso lineal). Un proceso $\{X_t\}$ es **lineal** (*linear process*) si

$$
X_t=\sum_{j=0}^{\infty}\psi_j\,Z_{t-j},\qquad Z_t\sim\mathrm{RB}(0,\sigma^2),\qquad \sum_{j=0}^\infty\psi_j^2<\infty .\tag{4.1}
$$

Como solo usa el presente y el pasado del ruido, se llama además **causal**. Los números $\psi_j$ son los **pesos** o coeficientes del filtro, y $\psi_0=1$ en todos los modelos de este capítulo.

La serie infinita converge en media cuadrática por el criterio de Cauchy del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html), así que $X_t$ está bien definido. Lo importante es que su estructura de covarianza se calcula de un tirón.

**Proposición 4.2** (autocovarianza de un proceso lineal). Un proceso lineal es estacionario, tiene media cero y su autocovarianza es

$$
\gamma(h)=\sigma^2\sum_{j=0}^{\infty}\psi_j\,\psi_{j+|h|},\qquad h\in\mathbb Z .\tag{4.2}
$$

La serie converge absolutamente. Si además $\sum_j|\psi_j|<\infty$, entonces $\sum_h|\gamma(h)|<\infty$.

**Demostración · [Proposición 4.2](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-prop-autocov-lineal).** Sea $S_m=\sum_{j=0}^m\psi_jZ_{t-j}$. Por [(4.1)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-lineal) y el criterio de Cauchy, $S_m\to X_t$ en media cuadrática. La media es el límite de las medias: $E\,X_t=\lim E\,S_m=0$. El producto escalar $\langle U,V\rangle=E(UV)$ es continuo en $L^2$ (por Cauchy-Schwarz), de modo que $E(X_tX_{t+h})=\lim_m E(S_m\,S'_m)$, donde $S'_m=\sum_{k=0}^m\psi_kZ_{t+h-k}$. Como el ruido blanco no tiene correlación, $E(Z_{t-j}Z_{t+h-k})$ vale $\sigma^2$ si $t-j=t+h-k$, es decir $k=j+h$, y 0 en los demás casos. Solo sobreviven los términos con $k=j+h\ge0$, y

$$
E(S_mS'_m)=\sigma^2\sum_{j}\psi_j\psi_{j+h}\quad(\text{con } 0\le j,\ j+h\le m).
$$

Al hacer $m\to\infty$ queda [(4.2)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-gamma-lineal) para $h\ge0$; para $h<0$ se usa $\gamma(-h)=\gamma(h)$. El resultado no depende de $t$, así que el proceso es estacionario. Por Cauchy-Schwarz, $\sum_j|\psi_j\psi_{j+h}|\le\sum_j\psi_j^2<\infty$, lo que da la convergencia absoluta. Si $\sum|\psi_j|<\infty$, entonces $\sum_h|\gamma(h)|\le2\sigma^2\sum_h\sum_j|\psi_j||\psi_{j+h}|\le2\sigma^2\bigl(\sum_j|\psi_j|\bigr)^2<\infty$. $\blacksquare$

∎

Para que la media muestral se acerque a la verdadera basta que $\gamma(h)\to0$ ([cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html)); la condición más fuerte $\sum_h|\gamma(h)|<\infty$ además da la rapidez: la varianza de la media baja como $1/n$. El filtro no tiene por qué actuar sobre ruido: cualquier serie estacionaria puede pasar por una caja así. Es lo que hacen las **medias móviles** y las **diferencias** del [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html), que son filtros con pocos coeficientes.

**Proposición 4.3** (un filtro sobre una serie estacionaria). Sea $\{X_t\}$ estacionario con media $\mu$ y autocovarianza $\gamma_X$, y $\sum_j|a_j|<\infty$. Entonces $Y_t=\sum_ja_jX_{t-j}$ converge en media cuadrática y casi seguro, es estacionario con media $\mu\sum_ja_j$ y

$$
\gamma_Y(h)=\sum_{j}\sum_{k}a_j\,a_k\,\gamma_X(h+k-j).\tag{4.3}
$$

**Demostración · [Proposición 4.3](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-prop-filtro).** Sea $m_2=\sqrt{\gamma_X(0)+\mu^2}$, la norma de $X_t$ en $L^2$, que no depende de $t$. Por la desigualdad triangular, $\bigl\|\sum_{j=n}^{m}a_jX_{t-j}\bigr\|_2\le m_2\sum_{j=n}^m|a_j|\to0$: la serie es de Cauchy en $L^2$ y converge. También $E\sum_j|a_j||X_{t-j}|\le m_2\sum|a_j|<\infty$, así que la serie converge absolutamente casi seguro (véase [modos de convergencia](https://aaramirez.github.io/mate-probabilidades-avanzadas/05-modos-de-convergencia.html)). La media sale por continuidad. Para la covarianza, $\operatorname{Cov}(Y_t,Y_{t+h})$ es el límite de $\sum_{j,k}a_ja_k\operatorname{Cov}(X_{t-j},X_{t+h-k})$, y $\operatorname{Cov}(X_{t-j},X_{t+h-k})=\gamma_X(h-k+j)$. Con el cambio de nombre $j\leftrightarrow k$ (los dos sumandos corren en $\mathbb Z$) queda [(4.3)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-filtro); no depende de $t$. $\blacksquare$

∎

Un ejemplo: con $a_0=1$, $a_1=-1$ (la diferencia $\nabla$) sobre $Z_t$, la salida $Z_t-Z_{t-1}$ tiene $\gamma(0)=2\sigma^2$ y $\gamma(1)=-\sigma^2$: autocorrelación $-0{,}5$ en el retardo 1, que no estaba en la entrada. **Un filtro crea autocorrelación.**

> **Laboratorio interactivo: El filtro lineal: pasa ruido blanco por un filtro cuyos coeficientes arrastras y mira la serie que sale**
>
> Trece coeficientes $\psi_0,\dots,\psi_{12}$, como barras que se arrastran con el ratón o el dedo (o con un deslizador de respaldo). A la entrada va un ruido blanco con semilla 2026. Se dibujan juntas la entrada y la salida, y la autocorrelación teórica $\sigma^2\sum\psi_j\psi_{j+h}$ junto a la muestral. Prueba la media móvil de 5, la diferencia y el AR(1) truncado: ¿qué filtro deja la salida más suave y por qué? ¿Qué suma de coeficientes anula una constante?
>
> El filtro es una caja con una entrada y una salida: cada valor de salida es una suma ponderada de la entrada actual y de las pasadas. Con ψ = (1, 0, …, 0) la salida es el ruido mismo; con coeficientes que decaen, la salida «recuerda» al ruido de antes y aparece autocorrelación. La autocorrelación vale cero a partir del retardo 13 porque el filtro solo tiene 13 coeficientes.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-lab-3

## Promedios móviles MA(q) y de orden infinito

> **Imagínalo así.** Piensa en la nota de un curso que es el promedio de las tres últimas tareas. Dos notas seguidas comparten dos tareas: están muy relacionadas. Una nota y la que viene tres semanas después no comparten ninguna tarea: no tienen nada en común. La memoria llega exactamente hasta donde llega la ventana.

**Definición 4.4** (promedio móvil de orden q). Un proceso $\{X_t\}$ es un **promedio móvil de orden $q$**, MA($q$) (*moving average of order $q$*), si

$$
X_t=Z_t+\theta_1Z_{t-1}+\cdots+\theta_qZ_{t-q}=\theta(B)Z_t,\qquad \theta(z)=1+\theta_1z+\cdots+\theta_qz^q,\tag{4.4}
$$

con $\theta_q\ne0$, donde $B$ es el operador de retardo (*backshift operator*) del [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html). Se escribe $\theta_0=1$. Un **MA($\infty$)** es el proceso lineal [(4.1)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-lineal) con infinitos pesos $\theta_j=\psi_j$.

El MA($q$) es un proceso lineal con $\psi_j=\theta_j$ para $j\le q$ y $0$ después: tiene solo $q+1$ pesos, de modo que siempre es estacionario, sean cuales sean los $\theta_j$.

**Proposición 4.5** (la autocovarianza de un MA(q) se corta). Para un MA($q$),

$$
\gamma(h)=\begin{cases}\sigma^2\sum_{j=0}^{q-|h|}\theta_j\theta_{j+|h|},&|h|\le q,\\0,&|h|>q.\end{cases}\tag{4.5}
$$

**Demostración · [Proposición 4.5](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-prop-ma-corte).** Es la fórmula [(4.2)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-gamma-lineal) con $\psi_j=\theta_j$ para $0\le j\le q$ y $\psi_j=0$ para $j>q$. Para $h\ge0$ el término $\psi_j\psi_{j+h}$ es no nulo solo si $j\le q$ y $j+h\le q$, es decir, $0\le j\le q-h$. Si $h>q$ no hay ningún $j$ que cumpla las dos condiciones: la suma es vacía y vale 0. Para $h<0$ se usa la simetría. $\blacksquare$

∎

La figura muestra de dónde sale el corte: para calcular $\gamma(h)$ se escriben los pesos y, debajo, los mismos corridos $h$ lugares; se multiplican los que quedan uno sobre otro y se suma. Si el corrimiento supera el largo del filtro, no queda nada encima.

*Diagrama: **La autocovarianza de un MA(2) por solapamiento.** Con $\theta=(0{,}8;\ 0{,}5)$: los pesos $(1;\ 0{,}8;\ 0{,}5)$ se escriben dos veces, la segunda copia corrida $h$ lugares, y se suman los productos de las columnas que coinciden. Da $\gamma(0)=1{,}89\sigma^2$, $\gamma(1)=1{,}2\sigma^2$, $\gamma(2)=0{,}5\sigma^2$ y, con $h=3$, ninguna columna coincide: $\gamma(3)=0$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-2))

**MA(1) y MA(2).** La autocorrelación (*autocorrelation function*, ACF) sale de dividir entre $\gamma(0)$. Para el MA(1), $\gamma(0)=\sigma^2(1+\theta^2)$ y $\gamma(1)=\sigma^2\theta$, de modo que

$$
\rho(1)=\frac{\theta}{1+\theta^2},\qquad\rho(h)=0\ \ (h\ge2).\tag{4.6}
$$

Como $1+\theta^2\ge2|\theta|$, siempre $|\rho(1)|\le\tfrac12$: **un MA(1) no puede tener una autocorrelación mayor que $0{,}5$**. Además $\theta$ y $1/\theta$ dan la misma $\rho(1)$ (con $\theta=0{,}5$ y con $\theta=2$, $\rho(1)=0{,}4$): dos modelos distintos con la misma autocorrelación, cuya consecuencia (la **invertibilidad**, *invertibility*) es del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html). Para el MA(2), $\gamma(0)=\sigma^2(1+\theta_1^2+\theta_2^2)$, $\gamma(1)=\sigma^2\theta_1(1+\theta_2)$ y $\gamma(2)=\sigma^2\theta_2$. Con $\theta=(0{,}8;\ 0{,}5)$, $\rho(1)=0{,}6349$, $\rho(2)=0{,}2646$ y $\rho(h)=0$ desde el 3.

*Diagrama: **La autocorrelación de un MA(1) según $\theta$.** La curva $\rho(1)=\theta/(1+\theta^2)$ llega a su máximo de $0{,}5$ en $\theta=1$ y a su mínimo de $-0{,}5$ en $\theta=-1$. Los puntos $\theta=0{,}5$ y $\theta=2$ comparten la altura $0{,}4$: la misma autocorrelación con dos coeficientes, uno el inverso del otro.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-3))

El corte se ve en una serie simulada con el MA(2) anterior (500 valores, semilla 2026 de NumPy): $r(1)=0{,}674$ y $r(2)=0{,}256$ (teóricos: $0{,}635$ y $0{,}265$), y los cuatro retardos siguientes valen $-0{,}031$; $-0{,}057$; $-0{,}004$; $0{,}051$, dentro de la banda de $\pm0{,}0877$.

> **Laboratorio interactivo: Un MA(2): mueve θ₁ y θ₂ y mira cómo la autocorrelación se anula después del retardo 2**
>
> Dos deslizadores para $\theta_1\in[-2,2]$ y $\theta_2\in[-1{,}5,1{,}5]$, con una serie simulada (semilla 2026), su autocorrelación teórica (barras) y muestral (puntos) con la banda de Bartlett en la autocorrelación (para los retardos desde el 3) y la de $\pm1{,}96/\sqrt n$ en la parcial, y la parcial teórica. Con $\theta_2=0$ el modelo es un MA(1): prueba $\theta=0{,}5$ y $\theta=2$. ¿Se anula la autocorrelación teórica en el 3 siempre? ¿Y la muestral? ¿Cuántos de los 18 restantes salen de la banda de Bartlett por azar?
>
> Mueve θ₁ y θ₂ y mira las barras verdes de la autocorrelación: valen cero desde el retardo 3, para cualquier valor. En cambio las de la parcial, a la derecha, decaen pero no se cortan. Con el mismo ruido, la serie cambia de forma al cambiar θ.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-lab-2

**Orden infinito.** Si se deja crecer $q$ se obtiene el MA($\infty$): $X_t=\sum_{j\ge0}\psi_jZ_{t-j}$ con $\sum\psi_j^2<\infty$, que es el proceso lineal de la sección anterior. Su autocovarianza ya no se corta, pero tampoco hace falta que sea mala: con $\psi_j=\phi^j$ y $|\phi|<1$ vale $\sigma^2\phi^{|h|}/(1-\phi^2)$, como se verá en la sección siguiente. Un resultado clásico (enunciado, sin demostración) va en sentido contrario: un proceso estacionario con $\gamma(h)=0$ para $|h|>q$ siempre se puede escribir como un MA($q$) de algún ruido blanco, de modo que **el corte de la autocovarianza caracteriza a la familia MA**.

## Autorregresivos AR(1) y AR(p)

> **Imagínalo así.** Una sala se enfría hacia la temperatura exterior: cada hora conserva una fracción $\phi$ de lo que se había alejado de ella y recibe una perturbación nueva (una puerta que se abre). Con $\phi=0{,}9$ se recupera despacio; con $\phi=0{,}3$ casi enseguida; con $\phi=1$ nunca vuelve, y cualquier puerta abierta cambia el nivel para siempre.

**Definición 4.6** (autorregresivo de orden p). Un proceso estacionario $\{X_t\}$ es un **autorregresivo de orden $p$**, AR($p$) (*autoregressive*), si

$$
X_t=\phi_1X_{t-1}+\cdots+\phi_pX_{t-p}+Z_t,\qquad\text{es decir}\qquad\phi(B)X_t=Z_t,\tag{4.7}
$$

con $\phi(z)=1-\phi_1z-\cdots-\phi_pz^p$ y $\phi_p\ne0$. Se llama **regresión** porque $X_t$ se explica con sus propios valores pasados, y el $Z_t$ de hoy es lo que el pasado no explica.

Para el AR(1), $X_t=\phi X_{t-1}+Z_t$, el valor de $\phi$ decide todo. Aquí está lo que se puede demostrar.

**Teorema 4.7** (soluciones del AR(1)). Sea $Z_t\sim\mathrm{RB}(0,\sigma^2)$ y la ecuación $X_t=\phi X_{t-1}+Z_t$.

1. Si $|\phi|<1$ existe una única solución estacionaria, $X_t=\sum_{j\ge0}\phi^jZ_{t-j}$, y es causal.
2. Si $|\phi|>1$ existe una única solución estacionaria, $X_t=-\sum_{j\ge1}\phi^{-j}Z_{t+j}$, que no es causal: depende del ruido del futuro.
3. Si $|\phi|=1$ no existe ninguna solución estacionaria.

*Diagrama: **Iterar hacia atrás.** Se sustituye $X_{t-1}$ por su propia ecuación una y otra vez: después de $k$ pasos queda la suma de los ruidos $Z_t,\phi Z_{t-1},\dots,\phi^{k-1}Z_{t-k+1}$ más el resto $\phi^kX_{t-k}$. Si $|\phi|<1$ el resto se apaga (el panel del medio) y queda la solución causal; si $|\phi|>1$ crece y hay que iterar hacia adelante; con $|\phi|=1$ ni una cosa ni la otra.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-5))

**Demostración · [Teorema 4.7](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-teo-ar1).** **Caso 1.** La serie $\sum\phi^jZ_{t-j}$ es un proceso lineal con $\sum\phi^{2j}<\infty$ y resuelve la ecuación: $\phi X_{t-1}+Z_t=\sum_{j\ge0}\phi^{j+1}Z_{t-1-j}+Z_t=\sum_{j\ge0}\phi^jZ_{t-j}=X_t$. Unicidad: si $X_t$ es una solución estacionaria cualquiera, iterar $k$ veces da $X_t=\sum_{j=0}^{k-1}\phi^jZ_{t-j}+\phi^kX_{t-k}$, y como $E X_{t-k}^2=m$ no depende de $k$, $E\bigl(X_t-\sum_{j<k}\phi^jZ_{t-j}\bigr)^2=\phi^{2k}m\to0$. Entonces $X_t$ es el límite en media cuadrática de la suma: es la solución dada. **Caso 2.** Se despeja $X_{t}=\phi^{-1}X_{t+1}-\phi^{-1}Z_{t+1}$ e iterar hacia adelante $k$ veces da $X_t=-\sum_{j=1}^{k}\phi^{-j}Z_{t+j}+\phi^{-k}X_{t+k}$. Con $|\phi^{-1}|<1$ el resto tiende a cero en media cuadrática por el mismo argumento, y la única solución estacionaria es $-\sum_{j\ge1}\phi^{-j}Z_{t+j}$ (se comprueba que la resuelve como en el caso 1). **Caso 3.** Sea $|\phi|=1$ y supóngase que $X_t$ es una solución estacionaria, con $E X_t^2=m<\infty$. Iterar $n$ veces da $X_t-\phi^nX_{t-n}=\sum_{j=0}^{n-1}\phi^jZ_{t-j}$. El segundo miembro tiene media cero y varianza $n\sigma^2$, así que $E(X_t-\phi^nX_{t-n})^2=n\sigma^2$. Pero por la desigualdad triangular, $\|X_t-\phi^nX_{t-n}\|_2\le\|X_t\|_2+\|X_{t-n}\|_2=2\sqrt m$ y por lo tanto $n\sigma^2\le4m$ para todo $n$, lo que es imposible si $\sigma^2>0$. $\blacksquare$

∎

Del caso 2 se puede decir más. Si $|\phi|>1$, el nuevo ruido $\tilde Z_t=X_t-\phi^{-1}X_{t-1}$ es blanco con varianza $\sigma^2/\phi^2$ y $X_t=\phi^{-1}X_{t-1}+\tilde Z_t$ es un AR(1) **causal** con coeficiente $\phi^{-1}$ (ejercicio 4). Con $\phi=2$ y $\sigma^2=1$ es el mismo proceso, en la práctica, que un AR(1) con $\phi=\tfrac12$ y $\sigma^2=\tfrac14$: no se pierde nada al quedarse con la versión causal. El caso $|\phi|=1$ es el **paseo al azar** (*random walk*), $X_t=X_{t-1}+Z_t$; su varianza crece como $t\sigma^2$ (el [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) la trata y el [curso de procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/02-paseo-al-azar.html) lo estudia como proceso).

*Diagrama: **Tres regímenes del AR(1).** Arriba, la misma serie de ruido pasada por $\phi=0{,}9$ (da vueltas largas y vuelve a la media), $\phi=-0{,}9$ (zigzaguea) y $\phi=1$ (un paseo al azar que se va: de $-2{,}5$ a $19{,}5$ en 200 pasos). Abajo, los pesos del ruido: $0{,}9^j$ sobre el ruido pasado, para $\phi=0{,}9$, y $-2^{-j}$ sobre el ruido **futuro**, para $\phi=2$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-4))

**La autocorrelación del AR(1).** Con $\psi_j=\phi^j$ en [(4.2)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-gamma-lineal),

$$
\gamma(h)=\sigma^2\sum_{j\ge0}\phi^{2j+|h|}=\frac{\sigma^2\phi^{|h|}}{1-\phi^2},\qquad\rho(h)=\phi^{|h|}.\tag{4.8}
$$

La autocorrelación decae como una exponencial: con $\phi=0{,}8$ vale $0{,}8;\ 0{,}64;\ 0{,}512;\ 0{,}410;\ 0{,}328$, y con $\phi=-0{,}8$ los mismos números alternando de signo. Cuanto más cerca de 1, más lenta la caída: con $\phi=0{,}9$ hacen falta 29 retardos para bajar de $0{,}05$. Una serie simulada de 200 valores con $\phi=0{,}8$ y la semilla 2026 de NumPy da $r(1)=0{,}852$ y $r(2)=0{,}686$: algo mayores que los teóricos, porque con $n$ finito $\hat\rho$ es un estimador con error (el laboratorio usa su propio generador y sus cifras cambian).

> **Laboratorio interactivo: Mueve φ de un AR(1) de −0,99 a 0,99 y mira la serie, su autocorrelación y qué pasa al llegar a 1**
>
> Un deslizador para $\phi\in[-0{,}99,\ 0{,}99]$ y otro para el largo $n$. Se ven la serie simulada (siempre con el mismo ruido de semilla 2026, así que al mover $\phi$ la serie se deforma), la autocorrelación teórica $\phi^h$ junto a la muestral, y la parcial. El botón «Llevar φ a 1» hace $\phi=1$: ¿qué pasa con la serie y con la autocorrelación teórica? ¿Y con la muestral? ¿Con qué $\phi$ se necesitan más de 20 retardos para bajar de $0{,}05$?
>
> Mueve φ de −0,99 a 0,99: con φ cerca de 0 la serie parece ruido; con φ cerca de 1 da vueltas largas y la autocorrelación baja muy despacio; con φ negativo la serie zigzaguea y la autocorrelación alterna de signo. El botón «Llevar φ a 1» hace φ = 1: la serie es un paseo al azar, que no es estacionario.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-lab-1

**El AR($p$).** Para $p\ge2$ la fórmula de la solución se complica, pero se mantiene la idea: *si existe* una solución causal $X_t=\sum_{j\ge0}\psi_jZ_{t-j}$, entonces cada $X_{t-h}$ con $h\ge1$ depende solo de ruidos hasta $t-h<t$ y por lo tanto no tiene correlación con $Z_t$. Eso basta para obtener las ecuaciones que gobiernan la autocovarianza (sección 5). Cuándo existe esa solución causal lo dice el [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html): cuando todas las raíces de $\phi(z)$ quedan fuera del círculo unitario, condición que la sección siguiente anticipa.

## Ecuaciones en diferencias lineales con coeficientes constantes (repaso)

> **Imagínalo así.** Si cada mes el saldo de una cuenta es una combinación fija de los dos saldos anteriores, el saldo de hoy queda determinado por los dos primeros. Lo único que hay que averiguar es si, con el paso de los meses, esa herencia se desvanece, se oscila o se dispara; y eso lo dicen unas cuantas «velocidades» $m$, las raíces de una ecuación.

Una **ecuación en diferencias lineal homogénea de orden $p$** (*linear homogeneous difference equation*) es

$$
u_t-\phi_1u_{t-1}-\cdots-\phi_pu_{t-p}=0,\qquad t\in\mathbb Z,\tag{4.9}
$$

y su **polinomio característico** (*characteristic polynomial*) es $P(m)=m^p-\phi_1m^{p-1}-\cdots-\phi_p$. Entre $P$ y el polinomio autorregresivo $\phi(z)=1-\phi_1z-\cdots-\phi_pz^p$ hay una relación simple: $P(m)=m^p\phi(1/m)$. Por lo tanto, **las raíces $m$ de $P$ son los inversos de las raíces $z$ de $\phi$**: $m=1/z$. Lo que está dentro del círculo unitario en un polinomio queda fuera en el otro.

**Teorema 4.8** (solución de la ecuación en diferencias). Las soluciones de [(4.9)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-dif) forman un espacio vectorial de dimensión $p$. Si $P$ tiene raíces distintas $m_1,\dots,m_k$ con multiplicidades $r_1,\dots,r_k$ ($\sum r_i=p$), la solución general es

$$
u_t=\sum_{i=1}^k\bigl(c_{i0}+c_{i1}t+\cdots+c_{i,r_i-1}t^{r_i-1}\bigr)\,m_i^{\,t}.\tag{4.10}
$$

Si los $\phi_j$ son reales, las raíces complejas vienen en pares conjugados $m=re^{\pm i\omega}$ y cada par aporta términos de la forma $t^lr^t\cos(\omega t+\delta)$.

**Demostración · [Teorema 4.8](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-teo-dif).** La dimensión es $p$ porque [(4.9)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-dif) determina cada $u_t$ a partir de los $p$ anteriores (hacia adelante) o de los $p$ siguientes (hacia atrás, porque $\phi_p\ne0$): la solución queda fijada por $p$ valores consecutivos, y estos pueden ser cualesquiera. Basta entonces exhibir $p$ soluciones independientes. *Cada $t^lm^t$ con $l<r$ resuelve la ecuación si $m$ es una raíz de multiplicidad $r$.* Sea $c_0=1$ y $c_k=-\phi_k$; entonces $\sum_kc_km^{t-k}=m^{t-p}P(m)$. El operador $D=m\,\frac{d}{dm}$ cumple $D\,m^{t-k}=(t-k)m^{t-k}$, así que

$$
\sum_{k=0}^pc_k\,(t-k)^l\,m^{t-k}=D^l\bigl[m^{t-p}P(m)\bigr].
$$

Por la regla de Leibniz, $D^l[m^{t-p}P(m)]$ es una suma de términos con $P^{(i)}(m)$, $i\le l$, y todos valen 0 en una raíz de multiplicidad $r>l$. Es decir, $u_t=t^lm^t$ resuelve [(4.9)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-dif) para $l=0,\dots,r-1$. Son $p$ funciones en total y su independencia se comprueba con un determinante de tipo Vandermonde (se enuncia). Para coeficientes reales, si $m=re^{i\omega}$ es raíz también lo es $\bar m=re^{-i\omega}$, y la combinación real de $m^t$ y $\bar m^t$ es $r^t(a\cos\omega t+b\sin\omega t)=Cr^t\cos(\omega t+\delta)$. $\blacksquare$

∎

Lo que importa para las series está en el módulo de las raíces: cada término $t^lm^t$ tiende a cero si y solo si $|m|<1$, y lo hace como $|m|^t$ (con un factor polinómico que no vence a la exponencial). Entonces **la solución general decae a cero cuando todas las raíces $m$ de $P$ están dentro del círculo unitario**, es decir, cuando todas las raíces de $\phi(z)$ están fuera. Este es el criterio que el cap. 5 demuestra como equivalente a la causalidad del AR($p$). La forma de la solución la da el tipo de raíz:

- **raíz real positiva** $0<m<1$: decaimiento exponencial sin cambio de signo;
- **raíz real negativa** $-1<m<0$: decaimiento con alternancia de signo;
- **par complejo** $re^{\pm i\omega}$ con $r<1$: oscilación amortiguada con **periodo $2\pi/\omega$** y **envolvente** (*envelope*) $r^t$.

*Diagrama: **El plano complejo y las tres formas de la solución.** El círculo unitario separa lo que se apaga (raíces dentro) de lo que no. Se marcan tres raíces: $m=0{,}8$ (decaimiento suave), $m=-0{,}8$ (alternancia) y el par $0{,}6\pm0{,}49i$, de módulo $0{,}775$ y ángulo $0{,}685$ rad (oscilación de periodo $9{,}18$). A la derecha, la solución $u_t$ de cada una.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-6))

**El AR(2).** Con $P(m)=m^2-\phi_1m-\phi_2$, el ejemplo del capítulo es $\phi_1=1{,}2$ y $\phi_2=-0{,}6$. Sus raíces son $m=0{,}6\pm0{,}4899\,i$, de módulo $\sqrt{0{,}6}=0{,}7746$ y ángulo $\omega=0{,}6847$ rad, que da un periodo de $9{,}18$ instantes. Las raíces de $\phi(z)=1-1{,}2z+0{,}6z^2$ son $1\pm0{,}8165\,i$, de módulo $1{,}291=1/0{,}7746$: fuera del círculo. La región de $(\phi_1,\phi_2)$ en la que ambas raíces de $P$ quedan dentro del círculo es el **triángulo** $\phi_2+\phi_1<1$, $\phi_2-\phi_1<1$, $|\phi_2|<1$ (separando los casos de raíces reales y complejas se comprueba que son $P(1)>0$, $P(-1)>0$ y $|P(0)|<1$), y la parábola $\phi_1^2+4\phi_2=0$ lo parte en dos: debajo hay raíces complejas, arriba reales.

*Diagrama: **El triángulo de estacionariedad del AR(2).** En el plano $(\phi_1,\phi_2)$, el triángulo con vértices $(-2,-1)$, $(2,-1)$ y $(0,1)$ es la región donde las dos raíces están dentro del círculo. La parábola $\phi_1^2+4\phi_2=0$ separa raíces reales (arriba) de complejas (abajo, con ciclos). Se marcan el AR(2) del capítulo, $(1{,}2;\ -0{,}6)$, que oscila, y $(0{,}5;\ 0{,}3)$ del ejercicio 5, con raíces reales.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-7))

> **Laboratorio interactivo: Ecuaciones en diferencias: mueve las raíces del polinomio característico y mira la solución homogénea como una exponencial que decae o como una oscilación amortiguada**
>
> Un plano complejo con el círculo unitario: arrastra la raíz (o el par conjugado) y mira, a la derecha, la solución $u_t$ de $u_t=\phi_1u_{t-1}+\phi_2u_{t-2}$ con $u_{-1}=0$ y $u_0=1$, y la autocorrelación del AR(2) con esos coeficientes. Con raíces reales puedes mover las dos. ¿Qué pasa al acercar el módulo a 1? ¿Y al pasarlo? ¿Con qué ángulo la solución oscila más rápido? ¿Cómo se ve una raíz negativa?
>
> Arrastra el punto (o usa los deslizadores): el módulo de la raíz manda la rapidez con que la solución decae y el ángulo manda cuántas veces oscila. Una raíz real positiva da un decaimiento sin signo cambiante, una negativa da una alternancia de signo, un par complejo da una oscilación amortiguada de periodo 2π/ω. Al cruzar el círculo unitario la solución deja de decaer.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-lab-4

## La autocorrelación del AR decae, la del MA se corta: demostrado

> **Imagínalo así.** Una piedra que cae en un estanque produce ondas que se apagan; un golpe seco en una mesa deja un sonido que acaba de repente. El AR es el estanque: cada valor empuja al siguiente y el efecto se diluye sin llegar a cero. El MA es el golpe: el efecto dura exactamente $q$ instantes y desaparece.

Del MA ya se demostró el corte (proposición del MA). Del AR se demuestra primero la ecuación que gobierna la autocovarianza, y de ella el decaimiento.

**Proposición 4.9** (la ecuación que cumple la autocovarianza de un AR(p)). En un AR($p$) causal con $\gamma(h)=E(X_tX_{t+h})$,

$$
\gamma(h)-\phi_1\gamma(h-1)-\cdots-\phi_p\gamma(h-p)=\begin{cases}\sigma^2,&h=0,\\0,&h\ge1,\end{cases}\tag{4.11}
$$

y por lo tanto $\rho(h)-\phi_1\rho(h-1)-\cdots-\phi_p\rho(h-p)=0$ para todo $h\ge1$.

**Demostración · [Proposición 4.9](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-prop-yw).** Se multiplica [(4.7)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-ar) por $X_{t-h}$ y se toma esperanza: $\gamma(h)-\sum_k\phi_k\gamma(h-k)=E(Z_tX_{t-h})$. Por causalidad $X_{t-h}=\sum_j\psi_jZ_{t-h-j}$ depende de ruidos con índice $\le t-h$. Si $h\ge1$ ninguno de ellos es $Z_t$, de modo que $E(Z_tX_{t-h})=0$. Si $h=0$, solo el término $j=0$ ($\psi_0=1$) se correlaciona con $Z_t$ y $E(Z_tX_t)=\sigma^2$. Se divide entre $\gamma(0)$ para obtener la ecuación de $\rho$. $\blacksquare$

∎

El [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) usa esta ecuación, con autocovarianzas muestrales, para estimar los coeficientes (método de Yule-Walker).

Esta es **la misma ecuación en diferencias** [(4.9)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-dif), con $u_h=\rho(h)$, válida para $h\ge1$: la autocorrelación del AR es solución de la ecuación cuyo polinomio característico se estudió en la sección anterior. De ahí sale el decaimiento.

**Proposición 4.10** (la autocorrelación de un AR causal decae exponencialmente). Sea $\{X_t\}$ un AR($p$) causal y $m_1,\dots,m_k$ las raíces de $P$ ($|m_i|<1$), con $r=\max|m_i|$. Entonces para cada $r'\in(r,1)$ existe $C$ con $|\rho(h)|\le Cr'^{\,h}$ para todo $h\ge0$. Además, si $\phi_p\ne0$, no existe $q$ tal que $\rho(h)=0$ para todo $h>q$.

**Demostración · [Proposición 4.10](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-prop-ar-decae).** La sucesión $(\rho(h))_{h\ge1-p}$ (con $\rho(-k)=\rho(k)$) cumple [(4.11)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-yw) para $h\ge1$, que es la ecuación [(4.9)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-dif) sobre esos índices. Por el teorema de las ecuaciones en diferencias, $\rho(h)=\sum_i(c_{i0}+\cdots+c_{i,r_i-1}h^{r_i-1})m_i^h$. Cada término cumple $|h^lm_i^h|\le h^lr^h$ y $h^l(r/r')^h\to0$, así que está acotado, lo que da $|\rho(h)|\le Cr'^h$. Para la segunda afirmación: si $\rho(h)=0$ para todo $h>q$, se toman los $p$ valores consecutivos $\rho(q+1),\dots,\rho(q+p)$, todos nulos. La ecuación [(4.11)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-yw) con $h=q+p$ da $\phi_p\rho(q)=\rho(q+p)-\sum_{k<p}\phi_k\rho(q+p-k)=0$, y como $\phi_p\ne0$, $\rho(q)=0$. Repitiendo con $h=q+p-1,\dots$ se anulan $\rho(q-1),\dots,\rho(1)$ y, con $h=p$, $\rho(0)=0$, lo que contradice $\rho(0)=1$. $\blacksquare$

∎

Resumen: **la autocorrelación de un MA($q$) se corta en el retardo $q$; la de un AR($p$) no se corta nunca y decae como una combinación de exponenciales y oscilaciones amortiguadas**. Un AR(1) deja $\rho(h)=\phi^h$ (las raíces: $m=\phi$). Un AR(2) se calcula en dos pasos con [(4.11)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-yw): el caso $h=1$ da $\rho(1)=\phi_1+\phi_2\rho(1)$ (porque $\rho(-1)=\rho(1)$), de modo que

$$
\rho(1)=\frac{\phi_1}{1-\phi_2},\qquad\rho(h)=\phi_1\rho(h-1)+\phi_2\rho(h-2)\ \ (h\ge2).\tag{4.12}
$$

Con el ejemplo $\phi=(1{,}2;\ -0{,}6)$: $\rho(1)=1{,}2/1{,}6=0{,}75$, $\rho(2)=1{,}2\cdot0{,}75-0{,}6=0{,}30$, $\rho(3)=1{,}2\cdot0{,}30-0{,}6\cdot0{,}75=-0{,}09$, $\rho(4)=-0{,}288$, $\rho(5)=-0{,}2916$ y así sucesivamente: cruza el cero entre los retardos 2 y 3 y oscila. Con las raíces complejas del ejemplo, $\rho(h)=1{,}046\,(0{,}7746)^h\cos(0{,}6847\,h-0{,}297)$, que coincide con la recursión en los 13 primeros retardos con diferencias menores que $10^{-15}$. La varianza, de las ecuaciones $h=0,1,2$, es $\gamma(0)=3{,}571\sigma^2$.

*Diagrama: **La autocorrelación de un AR(2) paso a paso.** Dados $\phi_1=1{,}2$ y $\phi_2=-0{,}6$: primero $\rho(1)=\phi_1/(1-\phi_2)=0{,}75$; después $\rho(2)=\phi_1\rho(1)+\phi_2=0{,}30$, y desde ahí cada valor sale de los dos anteriores. A la derecha, las barras resultantes sobre la envolvente $\pm\,1{,}046\cdot0{,}7746^h$ y el coseno que las pasa por todos los puntos.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-8))

Los datos reales no son así de limpios. La demanda de electricidad en **niveles** tiene $r(1)=0{,}972$ y $r(12)=0{,}867$ (cap. 1): no es un AR(1), que con $\phi=0{,}972$ daría $0{,}972^{12}=0{,}711$ sin ondular. El AR sirve para lo que queda **después** de quitar tendencia y estación.

## La autocorrelación parcial se corta en el AR y decae en el MA

> **Imagínalo así.** La nota de hoy de un estudiante se parece a la de hace dos semanas, pero quizá solo porque ambas se parecen a la de la semana pasada. La correlación **parcial** pregunta cuánto se parecen una vez descontado lo que explica todo lo intermedio. En una cadena donde cada eslabón solo depende del anterior, ese resto es nulo desde el segundo eslabón.

La **autocorrelación parcial** $\phi_{hh}$ (*partial autocorrelation*, PACF) se definió en el [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html): es el último coeficiente del mejor predictor lineal de $X_t$ a partir de $X_{t-1},\dots,X_{t-h}$, es decir, la correlación entre $X_t$ y $X_{t-h}$ una vez descontada la parte lineal explicada por los valores intermedios. El mismo capítulo demuestra que en un AR($p$) vale $\phi_{hh}=0$ para $h>p$ y $\phi_{pp}=\phi_p$: el mejor predictor con más de $p$ retardos es el propio modelo, con coeficientes nulos más allá de $p$. En el AR(1) la parcial es $\phi$ en el retardo 1 y cero después; en el AR(2) del capítulo, $\phi_{11}=0{,}75$, $\phi_{22}=-0{,}6$ y $\phi_{33}=0$.

Para el MA ocurre lo contrario: **la parcial no se corta, decae**. Se demuestra a fondo para el MA(1), con la ecuación de predicción del cap. 3.

**Proposición 4.11** (la parcial de un MA(1)). Para $X_t=Z_t+\theta Z_{t-1}$ con $\theta\ne0$ y $|\theta|\ne1$,

$$
\phi_{hh}=-\frac{(-\theta)^h(1-\theta^2)}{1-\theta^{2(h+1)}},\qquad h\ge1 .\tag{4.13}
$$

En particular $\phi_{hh}\ne0$ para todo $h$ y, si $|\theta|<1$, $|\phi_{hh}|$ tiende a cero como $|\theta|^h$.

**Demostración · [Proposición 4.11](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#st04-prop-pacf-ma1).** Con $\sigma^2=1$, $\gamma(0)=1+\theta^2$ y $\gamma(1)=\theta$. Las ecuaciones $\Gamma_h\phi=\gamma_h$ del cap. 3, con $\phi=(\phi_{h1},\dots,\phi_{hh})$ y $\phi_{h,0}=-1$ y $\phi_{h,h+1}=0$ como convenios, dicen para $1<i<h$: $\theta\phi_{h,i-1}+(1+\theta^2)\phi_{h,i}+\theta\phi_{h,i+1}=0$. Esa ecuación en diferencias tiene polinomio característico $\theta m^2+(1+\theta^2)m+\theta$, con raíces $m=-\theta$ y $m=-1/\theta$, así que $\phi_{h,i}=A(-\theta)^i+B(-\theta)^{-i}$. Con los convenios, esa fórmula vale también en los extremos: la fila $i=1$ dice $(1+\theta^2)\phi_{h1}+\theta\phi_{h2}=\theta$, que es la ecuación general con $\phi_{h,0}=-1$; la fila $i=h$ dice $\theta\phi_{h,h-1}+(1+\theta^2)\phi_{hh}=0$, la general con $\phi_{h,h+1}=0$. Las dos condiciones son $A+B=-1$ y $A(-\theta)^{h+1}+B(-\theta)^{-(h+1)}=0$. De la segunda, $B=-A\theta^{2(h+1)}$, y de la primera, $A=-1/(1-\theta^{2(h+1)})$. Entonces $\phi_{hh}=A(-\theta)^h+B(-\theta)^{-h}=-\frac{(-\theta)^h}{1-\theta^{2(h+1)}}\bigl(1-\theta^{2}\bigr)$, que es [(4.13)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-pacf-ma1). $\blacksquare$

∎

Con $\theta=0{,}8$ la parcial vale $0{,}488$; $-0{,}312$; $0{,}222$; $-0{,}165$; $0{,}127$; $-0{,}099$: alterna de signo y cae despacio, sin llegar a cero. La fórmula, además, da lo mismo con $\theta$ y con $1/\theta$, como corresponde a procesos con la misma autocovarianza. Para un MA($q$) invertible hay un argumento general (el [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html) lo completa): un proceso invertible se escribe como un AR($\infty$), $Z_t=\sum_j\pi_jX_{t-j}$, y una infinidad de coeficientes no nulos impide que la parcial se corte. El MA(2) del capítulo da $\phi_{11}=0{,}635$, $\phi_{22}=-0{,}232$, $\phi_{33}=-0{,}105$, $\phi_{44}=0{,}191$, y sigue.

Hay una **dualidad**: lo que el AR hace con la autocorrelación, el MA lo hace con la parcial, y al revés.

| modelo | ACF | PACF |
|---|---|---|
| AR($p$) | decae | **se corta** en $p$ |
| MA($q$) | **se corta** en $q$ | decae |
| ARMA($p,q$) | decae | decae |

El ARMA, que no se ve hasta el [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html), llena la tercera fila. El cuadro de la figura muestra las tres huellas con modelos concretos.

*Diagrama: **Las huellas de cada familia.** Por filas: un AR(2) con $\phi=(1{,}2;\ -0{,}6)$, un MA(2) con $\theta=(0{,}8;\ 0{,}5)$ y un ARMA(1,1) con $\phi=0{,}8$ y $\theta=0{,}5$. En cada columna, las barras teóricas de la autocorrelación (izquierda) y de la parcial (derecha) en los 12 primeros retardos. Las barras que se cortan van en verde y las que decaen, en azul.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-9))

Con datos, las barras no son exactas y hace falta una regla para decidir cuándo una «cuenta». Para el ruido blanco la banda es $\pm1{,}96/\sqrt n$ ([cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html)). Para la parcial muestral de un AR($p$), en los retardos $h>p$ la varianza es aproximadamente $1/n$ (se enuncia): vale la misma banda. Para la autocorrelación muestral de un MA($q$), la fórmula de Bartlett da $\operatorname{Var}\hat\rho(h)\approx\bigl(1+2\sum_{j\le q}\rho(j)^2\bigr)/n$ para $h>q$: con el MA(2) de $\theta=(0{,}8;\ 0{,}5)$ y $n=500$ la banda correcta es $\pm0{,}1223$ y no $\pm0{,}0877$.

**Con una serie real.** El resto de la descomposición STL (*seasonal-trend decomposition using Loess*, descomposición estacional y de tendencia con regresión local) del logaritmo de la demanda ([cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html): 240 meses, desviación típica $0{,}0105$) es lo que queda después de quitar tendencia y estación. Su autocorrelación es $r(1)=0{,}301$ y después $0{,}038$; $-0{,}049$; $-0{,}017$; $-0{,}084$; $0{,}021$, y su parcial, $\hat\phi_{11}=0{,}301$ y luego $-0{,}058$; $-0{,}048$; $0{,}016$; $-0{,}093$; $0{,}079$. La banda es $\pm0{,}1265$: **solo el primer retardo sale**, en las dos. La autocorrelación se corta en 1 (un MA(1) con $\hat\theta=0{,}335$) y la parcial también (un AR(1) con $\hat\phi=0{,}301$). El AR(1) predice $\rho(2)=0{,}301^2=0{,}091$ y el MA(1), $0$; se observa $0{,}038$, que está entre los dos y cae dentro de la banda para ambos. Con 240 datos **no se puede distinguir**: eso lo resuelven los criterios de información del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html), y de cómo leer los correlogramas, el [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html).

*Diagrama: **El resto de la demanda: autocorrelación y parcial muestrales.** Los primeros 12 retardos de las 240 observaciones del resto STL del logaritmo, con la banda $\pm0{,}1265$. Solo el retardo 1 sale en las dos: $0{,}301$ en ambas. Una huella de «un solo retardo» es compatible con un MA(1) y con un AR(1).* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#04-diagrama-10))

### Práctica (en la terminal): Simula un AR(2) y un MA(2) con `ArmaProcess` y compara sus autocorrelaciones teóricas y muestrales, y las parciales

Vas a simular los dos modelos del capítulo con `statsmodels.tsa.arima_process.ArmaProcess`, a calcular sus `acf` y `pacf` teóricas y muestrales, y a mirar el corte de cada una. Al final mirarás las dos huellas en el resto STL de la demanda. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así y baja los datos:

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

Si ya la tienes, solo entra en la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. En Python. Guarda este programa como `ar_ma.py` en la carpeta.

```
"""AR(2) y MA(2) simulados: autocorrelación y parcial teóricas frente a muestrales; y el resto STL de la demanda.
Uso: python ar_ma.py   (en la carpeta series, con el entorno activado; escribe ar_ma.png)"""
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.tsa.arima_process import ArmaProcess
from statsmodels.tsa.seasonal import STL
from statsmodels.tsa.stattools import acf, pacf

from series import demanda

n, L = 500, 12
# ArmaProcess recibe los polinomios con el signo de phi(B) y theta(B): ar = [1, -phi1, -phi2], ma = [1, theta1, theta2]
# (el segundo dato es q, el orden del MA, para la banda de Bartlett; None si el modelo es un AR)
modelos = {"AR(2): phi = (1,2; -0,6)": (ArmaProcess([1, -1.2, 0.6], [1]), None),
           "MA(2): theta = (0,8; 0,5)": (ArmaProcess([1], [1, 0.8, 0.5]), 2)}
banda = 1.96 / np.sqrt(n)
fig, ejes = plt.subplots(2, 2, figsize=(11, 7))
for fila, (nombre, (proceso, q)) in enumerate(modelos.items()):
    rng = np.random.default_rng(2026)   # la misma semilla para cada modelo
    x = proceso.generate_sample(nsample=n, distrvs=rng.standard_normal, burnin=200)
    teo_a, teo_p = proceso.acf(lags=L + 1), proceso.pacf(lags=L + 1)
    mue_a, mue_p = acf(x, nlags=L, fft=False), pacf(x, nlags=L, method="ywm")
    print(nombre, " estacionario:", proceso.isstationary, " invertible:", proceso.isinvertible)
    print("  acf  teórica", np.round(teo_a[1:7], 3), " muestral", np.round(mue_a[1:7], 3))
    print("  pacf teórica", np.round(teo_p[1:7], 3), " muestral", np.round(mue_p[1:7], 3))
    print("  retardos 1..30 fuera de la banda ±%.4f:  acf" % banda, [h for h in range(1, 31) if abs(acf(x, nlags=30, fft=False)[h]) > banda][:10],
          " pacf", [h for h in range(1, 31) if abs(pacf(x, nlags=30, method="ywm")[h]) > banda])
    if q:   # banda de Bartlett para h > q: 1,96 sqrt((1 + 2 suma de rho(j)^2, j = 1..q) / n)
        bart = 1.96 * np.sqrt((1 + 2 * np.sum(teo_a[1:q + 1] ** 2)) / n)
        print("  acf, retardos %d..30 fuera de la banda de Bartlett ±%.4f:" % (q + 1, bart),
              [h for h in range(q + 1, 31) if abs(acf(x, nlags=30, fft=False)[h]) > bart])
    for col, (teo, mue, tit) in enumerate(((teo_a, mue_a, "autocorrelación"), (teo_p, mue_p, "parcial"))):
        ax = ejes[fila, col]
        ax.bar(range(1, L + 1), teo[1:L + 1], width=0.5, color="tab:green", label="teórica")
        ax.plot(range(1, L + 1), mue[1:L + 1], "o", color="tab:purple", label="muestral")
        ax.axhline(banda, ls="--", c="gray")
        ax.axhline(-banda, ls="--", c="gray")
        ax.axhline(0, c="k", lw=0.6)
        ax.set_title(f"{nombre}: {tit}")
        ax.set_xlabel("retardo h")
        if fila == 0 and col == 0:
            ax.legend()
plt.tight_layout()
plt.savefig("ar_ma.png", dpi=120)
plt.show()

# el resto STL del logaritmo de la demanda: ¿qué huella deja?
resto = STL(np.log(demanda()), period=12, robust=True).fit().resid
print("\nResto STL: n =", len(resto), " banda ±%.4f" % (1.96 / np.sqrt(len(resto))))
print("  acf ", np.round(acf(resto, nlags=6, fft=False)[1:], 3))
print("  pacf", np.round(pacf(resto, nlags=6, method="ywm")[1:], 3))
```

```
python ar_ma.py
```

2. En R. Guarda este guion como `ar_ma.R` y córrelo con `Rscript ar_ma.R`, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador (solo usa el paquete `stats`, que viene con R).

```
# AR(2) y MA(2) simulados: autocorrelación y parcial teóricas (ARMAacf) frente a muestrales
# En R los coeficientes llevan el signo de la ecuación: X_t = phi1 X_{t-1} + ... + Z_t + theta1 Z_{t-1} + ...
set.seed(2026)
n <- 500
ar2 <- arima.sim(model = list(ar = c(1.2, -0.6)), n = n)
ma2 <- arima.sim(model = list(ma = c(0.8, 0.5)), n = n)
cat("AR(2): acf teórica ", round(ARMAacf(ar = c(1.2, -0.6), lag.max = 6)[-1], 3), "\n")
cat("AR(2): acf muestral", round(acf(ar2, lag.max = 6, plot = FALSE)$acf[-1], 3), "\n")
cat("AR(2): pacf teórica ", round(ARMAacf(ar = c(1.2, -0.6), lag.max = 6, pacf = TRUE), 3), "\n")
cat("AR(2): pacf muestral", round(pacf(ar2, lag.max = 6, plot = FALSE)$acf, 3), "\n")
cat("MA(2): acf teórica ", round(ARMAacf(ma = c(0.8, 0.5), lag.max = 6)[-1], 3), "\n")
cat("MA(2): acf muestral", round(acf(ma2, lag.max = 6, plot = FALSE)$acf[-1], 3), "\n")
cat("MA(2): pacf teórica ", round(ARMAacf(ma = c(0.8, 0.5), lag.max = 6, pacf = TRUE), 3), "\n")
cat("MA(2): pacf muestral", round(pacf(ma2, lag.max = 6, plot = FALSE)$acf, 3), "\n")
cat("banda ±", round(1.96 / sqrt(n), 4), "\n")
par(mfrow = c(2, 2))
acf(ar2, lag.max = 12, main = "AR(2): autocorrelación")
pacf(ar2, lag.max = 12, main = "AR(2): parcial")
acf(ma2, lag.max = 12, main = "MA(2): autocorrelación")
pacf(ma2, lag.max = 12, main = "MA(2): parcial")
```

```
Rscript ar_ma.R
```

**Qué observar:** que los dos procesos son estacionarios e invertibles, pero solo uno de cada par se corta. En el AR(2), la autocorrelación teórica ($0{,}75$; $0{,}30$; $-0{,}09$; $-0{,}288$; $-0{,}292$; $-0{,}177$) decae oscilando y la parcial vale $0{,}75$ y $-0{,}60$ y luego cero: la muestral de 500 valores da cerca de $0{,}753$ y $-0{,}680$, y desde el tercero casi todo queda dentro de la banda de $\pm0{,}0877$. En el MA(2), se corta la autocorrelación ($0{,}635$; $0{,}265$; luego cero) y la parcial teórica ($0{,}635$; $-0{,}232$; $-0{,}105$; $0{,}191$…) decae sin anularse. Con la banda ingenua $\pm0{,}0877$ salen del 3 al 30 cinco retardos del MA(2) (14, 20, 21, 22 y 28), pero esa es la banda del ruido blanco; con la de Bartlett, $\pm0{,}1223$, solo sale el 21, lo esperable por azar: no es un segundo corte. En el resto STL de la demanda solo el retardo 1 sale de $\pm0{,}1265$ ($0{,}301$ en las dos), y no se distingue un AR(1) de un MA(1). R usa otro generador que NumPy: sus cifras muestrales difieren, las teóricas no.

> **En la práctica.** **Dónde viven el AR y el MA.** `statsmodels.tsa.arima_process.ArmaProcess` simula procesos y da sus `acf` y `pacf` teóricas; en R lo hacen `arima.sim` y `ARMAacf`. Un AR de orden bajo se estima por mínimos cuadrados y sirve para pronósticos de corto plazo (carga de una red eléctrica, tráfico de una antena, llamadas en un centro de contacto) y como bloque de modelos mayores. En telecomunicaciones y audio, un AR modela la envolvente espectral de la voz en los códecs de **codificación predictiva lineal** (*linear predictive coding*, LPC): se transmiten los coeficientes y el residuo, no la señal. Los MA son las medias móviles de los tableros: 7 días de casos, 12 meses de ventas. En finanzas, los rendimientos diarios suelen tener autocorrelación dentro de la banda: casi ruido blanco.

## Ejercicios

**Ejercicio 4.1** ★☆☆. Para $X_t=Z_t+0{,}6Z_{t-1}$ con $\sigma^2=1$, calcula $\gamma(0)$, $\gamma(1)$, $\rho(1)$ y $\rho(2)$. ¿Cuánto vale $\rho(1)$ si $\theta=1/0{,}6$?

**Pista.** Usa $\gamma(0)=\sigma^2(1+\theta^2)$ y $\gamma(1)=\sigma^2\theta$.

**Solución.** $\gamma(0)=1{,}36$, $\gamma(1)=0{,}6$, $\rho(1)=0{,}6/1{,}36=0{,}4412$ y $\rho(2)=0$. Con $\theta=1/0{,}6=1{,}667$: $\rho(1)=1{,}667/(1+2{,}778)=0{,}4412$: el mismo valor.

**Ejercicio 4.2** ★☆☆. Un AR(1) tiene $\phi=-0{,}7$ y $\sigma^2=4$. Halla $\gamma(0)$ y $\rho(1),\dots,\rho(4)$. ¿Cómo se ve la serie?

**Pista.** $\gamma(0)=\sigma^2/(1-\phi^2)$ y $\rho(h)=\phi^h$.

**Solución.** $\gamma(0)=4/0{,}51=7{,}843$; $\rho=-0{,}7;\ 0{,}49;\ -0{,}343;\ 0{,}2401$. La serie zigzaguea: un valor alto tiende a ir seguido de uno bajo, y la autocorrelación alterna.

**Ejercicio 4.3** ★★☆. Para un MA(2) con $\theta=(0{,}6;\ -0{,}4)$ y $\sigma^2=1$, halla $\gamma(0)$, $\gamma(1)$, $\gamma(2)$ y las autocorrelaciones. Calcula $\rho(1)$ si $\theta_2=0$ y compáralo.

**Pista.** Usa $\gamma(1)=\theta_1(1+\theta_2)$ y $\gamma(2)=\theta_2$.

**Solución.** $\gamma(0)=1+0{,}36+0{,}16=1{,}52$; $\gamma(1)=0{,}6\cdot0{,}6=0{,}36$; $\gamma(2)=-0{,}4$. Entonces $\rho(1)=0{,}2368$ y $\rho(2)=-0{,}2632$. Con $\theta_2=0$, $\rho(1)=0{,}6/1{,}36=0{,}4412$: el segundo término reduce la correlación en el retardo 1 y crea una negativa en el 2.

**Ejercicio 4.4** ★★☆. Sea $|\phi|>1$ y $X_t=-\sum_{j\ge1}\phi^{-j}Z_{t+j}$ la solución estacionaria. Halla su autocovarianza y demuestra que $\tilde Z_t=X_t-\phi^{-1}X_{t-1}$ es ruido blanco con varianza $\sigma^2/\phi^2$. ¿Qué AR(1) causal comparte la autocovarianza de $\phi=2$, $\sigma^2=1$?

**Pista.** $X$ es un proceso lineal «hacia adelante» con pesos $-\phi^{-j}$: usa la misma cuenta de [(4.2)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-gamma-lineal). Después calcula $\operatorname{Cov}(\tilde Z_t,\tilde Z_{t+h})$ con $\gamma_X$.

**Solución.** $\gamma_X(h)=\sigma^2\sum_{j\ge1}\phi^{-j}\phi^{-j-|h|}=\sigma^2\phi^{-|h|}/(\phi^2-1)$. Entonces $\operatorname{Var}\tilde Z_t=\gamma_X(0)(1+\phi^{-2})-2\phi^{-1}\gamma_X(1)=\gamma_X(0)(1-\phi^{-2})=\sigma^2/\phi^2$. Para $h=1$, $\operatorname{Cov}(\tilde Z_t,\tilde Z_{t+1})=\gamma_X(1)(1+\phi^{-2})-\phi^{-1}\gamma_X(0)-\phi^{-1}\gamma_X(2)=\gamma_X(0)\bigl[\phi^{-1}+\phi^{-3}-\phi^{-1}-\phi^{-3}\bigr]=0$, y lo mismo para $h\ge2$. Así $X_t=\phi^{-1}X_{t-1}+\tilde Z_t$ es un AR(1) causal. Con $\phi=2$ y $\sigma^2=1$: coeficiente $1/2$ y varianza del ruido $1/4$.

**Ejercicio 4.5** ★★☆. Un AR(2) tiene $\phi=(0{,}5;\ 0{,}3)$. Comprueba con el triángulo que es estacionario y calcula $\rho(1)$, $\rho(2)$, $\rho(3)$. ¿Las raíces de $P$ son reales o complejas?

**Pista.** Triángulo: $\phi_2+\phi_1<1$, $\phi_2-\phi_1<1$, $|\phi_2|<1$. El discriminante de $P$ es $\phi_1^2+4\phi_2$.

**Solución.** $0{,}8<1$, $-0{,}2<1$ y $0{,}3<1$: está dentro. $\rho(1)=0{,}5/0{,}7=0{,}7143$; $\rho(2)=0{,}5\cdot0{,}7143+0{,}3=0{,}6571$; $\rho(3)=0{,}5\cdot0{,}6571+0{,}3\cdot0{,}7143=0{,}5429$. El discriminante es $0{,}25+1{,}2=1{,}45>0$: raíces reales: $m=(0{,}5\pm1{,}2042)/2=0{,}8521$ y $-0{,}3521$, y el decaimiento lo manda $0{,}8521$.

**Ejercicio 4.6** ★★★. Demuestra que $u_t=t\,m^t$ resuelve $u_t-2mu_{t-1}+m^2u_{t-2}=0$ (raíz doble $m$) y escribe la solución con $u_0=1$, $u_1=2m$ que da la respuesta del AR(2) con una raíz doble. ¿Decae si $|m|<1$ aunque tenga el factor $t$?

**Pista.** Sustituye: $tm^t-2m(t-1)m^{t-1}+m^2(t-2)m^{t-2}$. Para el límite, usa $t|m|^t\to0$.

**Solución.** $m^t[t-2(t-1)+(t-2)]=m^t\cdot0$. La solución general es $(c_1+c_2t)m^t$; con $u_0=1$, $c_1=1$ y con $u_1=2m$, $(1+c_2)m=2m$ da $c_2=1$, así $u_t=(1+t)m^t$. Si $|m|<1$, $t|m|^t\to0$ (la exponencial gana al polinomio), de modo que sí decae, aunque más despacio que $m^t$.

**Ejercicio 4.7** ★★★. Con la fórmula [(4.13)](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html#eq:st04-pacf-ma1), demuestra que para $0<|\theta|<1$ la parcial de un MA(1) cumple $\phi_{hh}\ne0$ para todo $h$ y que su signo alterna si $\theta>0$. Calcula $\phi_{33}$ para $\theta=0{,}8$.

**Pista.** El numerador $(-\theta)^h(1-\theta^2)$ no se anula si $\theta\ne0$, $|\theta|\ne1$.

**Solución.** El numerador es no nulo, el denominador es positivo y $(-\theta)^h$ alterna de signo con $h$ si $\theta>0$. Para $\theta=0{,}8$ y $h=3$: $\phi_{33}=-(-0{,}8)^3(1-0{,}64)/(1-0{,}8^8)=0{,}512\cdot0{,}36/0{,}8322=0{,}2215$, el valor del texto.

**Ejercicio 4.8** ★★☆. Con el resto STL de la demanda ($r(1)=0{,}301$, $r(2)=0{,}038$): ajusta por «momentos» un AR(1) y un MA(1) (iguala $\rho(1)$ a $r(1)$) y calcula el $\rho(2)$ que predice cada uno. ¿Cuál se acerca más al observado?

**Pista.** AR(1): $\hat\phi=r(1)$ y $\rho(2)=\hat\phi^2$. MA(1): $\theta/(1+\theta^2)=r(1)$ da una cuadrática en $\theta$, y $\rho(2)=0$.

**Solución.** AR(1): $\hat\phi=0{,}301$ y $\rho(2)=0{,}0906$. MA(1): $r\theta^2-\theta+r=0$ da $\hat\theta=(1-\sqrt{1-4r^2})/(2r)=0{,}335$ (la raíz con módulo menor que 1) y $\rho(2)=0$. El observado, $0{,}038$, está a $0{,}053$ del AR y a $0{,}038$ del MA: ligeramente más cerca del MA, pero la banda es $\pm0{,}1265$, y la diferencia no es significativa.

## Con la IA

### Prompt para la IA: Distingue AR de MA con mis correlogramas

```
Te paso la autocorrelación y la autocorrelación parcial muestrales de mi serie (hasta el retardo 20), el largo $n$ y la banda. Dime, en orden: qué retardos salen de la banda en cada una; si la huella es de un AR($p$), de un MA($q$) o de ambos y por qué; qué otras huellas esperarías si el modelo propuesto fuera cierto (por ejemplo, la autocorrelación teórica de un AR(2) con mis estimaciones); y qué dudas deja el tamaño de la muestra. No inventes valores: usa solo los que te doy.
```

## La idea clave

Un proceso lineal es ruido blanco pasado por un filtro con pesos $\psi_j$, y su autocovarianza es $\sigma^2\sum\psi_j\psi_{j+h}$. Si el filtro tiene $q$ pesos (un MA($q$)), la memoria acaba en el retardo $q$ y la autocorrelación se corta exactamente. Si cada valor depende del pasado de la serie (un AR), la autocorrelación obedece la ecuación en diferencias de su polinomio característico y decae como $m^h$ para las raíces $m$ dentro del círculo unitario: sin signo, alternando o con una oscilación amortiguada. El AR(1) es estacionario y causal si y solo si $|\phi|<1$; con $\phi=1$ es un paseo al azar. La parcial hace lo contrario de la autocorrelación: se corta en el AR y decae en el MA. En una serie real, una banda dice qué barras cuentan.

*El AR tiene memoria larga que se desvanece; el MA tiene memoria corta y exacta.*

## Pruébate

### Pruébate

- **¿Por qué un MA($q$) es siempre estacionario?**
  Respuesta: Porque es un proceso lineal con $q+1$ pesos y $\gamma(h)=\sigma^2\sum\psi_j\psi_{j+h}$ no depende de $t$.
- **¿Cuánto vale la autocorrelación de un MA(2) en el retardo 3?**
  Respuesta: Cero: las dos copias de los pesos, corridas 3 lugares, ya no se tocan.
- **¿Qué pasa con la solución estacionaria de un AR(1) cuando $\phi=1$?**
  Respuesta: No existe: la varianza de $X_t-X_{t-n}$ crece como $n\sigma^2$, pero un proceso estacionario la tiene acotada por $4EX^2$.
- **Un AR(2) tiene raíces complejas $0{,}6\pm0{,}49i$. ¿Cómo es su autocorrelación?**
  Respuesta: Una oscilación amortiguada de periodo $2\pi/0{,}685\approx9{,}2$ y envolvente $0{,}775^h$.
- **¿Por qué la autocorrelación del AR cumple la misma ecuación en diferencias que el proceso?**
  Respuesta: Porque al multiplicar la ecuación del AR por $X_{t-h}$ con $h\ge1$ el ruido $Z_t$ no se correlaciona con él y queda la ecuación homogénea.
- **La autocorrelación y la parcial de una serie se cortan en el retardo 1. ¿Qué modelo propones?**
  Respuesta: No se distingue entre MA(1) y AR(1); lo decide un criterio de información.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la matriz compañera de un AR($p$) y qué relación tienen sus valores propios con las raíces del polinomio característico?
   Pista: busca «companion matrix characteristic polynomial AR».
2. ¿Cómo comprime la voz un códec de predicción lineal (LPC) y cómo se estiman los coeficientes de cada trama de voz?
   Pista: busca «LPC coefficients autocorrelation method Levinson-Durbin frame».
3. ¿Qué es un proceso de Ornstein-Uhlenbeck y por qué se parece al AR(1) en tiempo continuo?
   Pista: busca «Ornstein-Uhlenbeck AR(1) discretization».
4. ¿Qué son los procesos de memoria larga (ARFIMA) y por qué sus autocorrelaciones decaen más lento que cualquier exponencial?
   Pista: busca «fractional differencing ARFIMA long memory».

## Para saber más

### Para saber más

- [Linear recurrence with constant coefficients](https://en.wikipedia.org/wiki/Linear_recurrence_with_constant_coefficients) · el polinomio característico y la solución general, en inglés
- [ArmaProcess](https://www.statsmodels.org/stable/generated/statsmodels.tsa.arima_process.ArmaProcess.html) · la clase de la práctica, con sus métodos acf, pacf, isstationary e isinvertible
- [Linear predictive coding](https://en.wikipedia.org/wiki/Linear_predictive_coding) · el AR en la compresión de voz, en inglés
- [Autoregressive model](https://en.wikipedia.org/wiki/Autoregressive_model) · definición, ecuaciones de Yule-Walker y región de estacionariedad, en inglés

---

# Procesos ARMA causales e invertibles

*Un autorregresivo recuerda su propio pasado, un promedio móvil recuerda los sustos recientes, y un ARMA hace las dos cosas con dos o tres parámetros: con $\phi=0{,}7$ y $\theta=0{,}4$ la autocorrelación en el primer retardo es $0{,}8186$ y sus pesos $\psi_j$ son una cola geométrica de razón $0{,}7$. Pero una ecuación $\phi(B)X_t=\theta(B)Z_t$ no siempre describe un proceso con sentido: puede no tener solución estacionaria, depender del futuro, o esconder parámetros que sobran. Todo se decide mirando las raíces de dos polinomios. Este capítulo demuestra que el ARMA es **causal** si las raíces de $\phi$ están fuera del círculo unitario y **invertible** si lo están las de $\theta$ (y que dos MA(1), con $\theta$ y con $1/\theta$, son indistinguibles en los datos), muestra que un factor común convierte un ARMA(1,1) con $\theta=-\phi$ en ruido blanco, y calcula con dos métodos la autocovarianza y la autocorrelación parcial. Al final, la función generadora de autocovarianzas explica por qué siempre se puede elegir la representación causal e invertible.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) se estudiaron por separado el **autorregresivo** (AR, *autoregressive*), cuya memoria se apaga poco a poco, y el de **promedios móviles** (MA, *moving average*), cuya memoria termina en seco. Aquí se juntan en el **ARMA** (*autoregressive moving average*). Del cap. 4 se usan el proceso lineal con $\gamma(h)=\sigma^2\sum_j\psi_j\psi_{j+h}$, el AR(1) causal y la regla «el MA(q) se corta después de $q$»; del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html), la autocorrelación parcial y el espacio $L^2$. La pregunta del capítulo es qué condiciones tiene que cumplir una receta $\phi(B)X_t=\theta(B)Z_t$ para ser un modelo **con sentido**, y la respuesta es la misma tres veces: mirar dónde están las raíces de un polinomio.

Los ejemplos son simulados, con una excepción: el resto de la descomposición STL (*seasonal-trend decomposition using Loess*, estacional y de tendencia con regresión local) del logaritmo de la demanda eléctrica, calculada en el [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html), al final de la primera sección.

*Diagrama: **Cómo se revisa un ARMA.** Se escriben los dos polinomios, se simplifica cualquier factor común, y se miran las raíces de $\phi$ (causalidad) y las de $\theta$ (invertibilidad). Una raíz que falla tiene su salida: el modelo no sirve tal cual, o se refleja la raíz y se cambia $\sigma^2$ para obtener otro modelo con la misma autocovarianza. Las secciones 2, 3, 4 y 7 recorren los rombos de este diagrama.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-1))

## El modelo ARMA(p, q) y sus polinomios

> **Imagínalo así.** Una casa con calefacción automática. La temperatura de hoy depende de la de ayer (la casa conserva el calor: la parte **autorregresiva**) y de los sustos recientes, como una puerta abierta anoche (la parte de **promedios móviles**: un golpe aislado que dura pocos períodos). Con las dos partes se describe con pocos números lo que con una sola exigiría muchos.

Un **proceso ARMA** mezcla en una sola ecuación $p$ valores pasados de la propia serie y $q$ valores pasados del **ruido blanco** (*white noise*, la sucesión de choques sin correlación del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html)).

**Definición 5.1** (proceso ARMA(p, q)). Un proceso estacionario $\{X_t\}$ es **ARMA(p, q)** si para todo $t$

$$
X_t-\phi_1X_{t-1}-\cdots-\phi_pX_{t-p}=Z_t+\theta_1Z_{t-1}+\cdots+\theta_qZ_{t-q},\tag{5.1}
$$

con $Z_t\sim\mathrm{RB}(0,\sigma^2)$ y con los polinomios

$$
\phi(z)=1-\phi_1z-\cdots-\phi_pz^p,\qquad \theta(z)=1+\theta_1z+\cdots+\theta_qz^q\tag{5.2}
$$

sin factores comunes, $\phi_p\ne0$ y $\theta_q\ne0$. En notación de retardo, $\phi(B)X_t=\theta(B)Z_t$. Si la media es $\mu\neq0$, el modelo se escribe para $X_t-\mu$.

El **polinomio autorregresivo** $\phi$ (*autoregressive polynomial*) y el **de promedios móviles** $\theta$ (*moving-average polynomial*) llevan toda la información sobre la estructura. Los casos conocidos son especiales: AR($p$) es ARMA($p,0$), MA($q$) es ARMA($0,q$) y el ruido blanco es ARMA(0,0). Dos cosas de la definición importan. La estacionariedad **se exige**: no es obvio que la ecuación tenga una solución estacionaria ni que sea única, y ese es el trabajo de la sección 2. Y la ausencia de factores comunes se exige porque, si los hay, la receta describe un modelo más pequeño (sección 4).

**Por qué mezclar.** Con $\phi=0{,}7$ y $\theta=0{,}4$ el ARMA(1,1) tiene pesos $\psi_0=1$, $\psi_1=\phi+\theta=1{,}1$ y $\psi_j=0{,}7\,\psi_{j-1}$ después: $1$; $1{,}1$; $0{,}77$; $0{,}539$; $0{,}3773$… Es un MA de orden infinito descrito con dos números. Un AR puro que imite esa serie necesitaría muchos retardos, y un MA puro, también. La **parsimonia** (*parsimony*), explicar con el menor número de parámetros, es la razón de ser del ARMA.

**Ejemplo 5.2** (el resto de la demanda es casi un AR(1)). Del logaritmo de la demanda se quita tendencia y estación con una STL robusta de periodo 12 (cap. 2). El resto tiene desviación típica $0{,}01047$ y autocorrelación $r_1=0{,}301$, $r_2=0{,}038$, $r_3=-0{,}049$ (la banda con $n=240$ es $\pm0{,}1265$): solo el primer retardo sale de la banda. Con ARIMA (*autoregressive integrated moving average*, que sin diferencias es un ARMA), la clase de `statsmodels`, se ajustan tres modelos sobre ese resto:

| modelo | parámetros estimados | AIC (criterio de información de Akaike, *Akaike information criterion*) |
|---|---|---|
| AR(1) | $\hat\phi=0{,}3074$ | $-1\,525{,}92$ |
| MA(1) | $\hat\theta=0{,}3214$ | $-1\,525{,}03$ |
| ARMA(1,1) | $\hat\phi=0{,}1765$; $\hat\theta=0{,}1449$ | $-1\,524{,}42$ |

El AR(1) y el MA(1) casi empatan (con un solo retardo significativo, los dos modelos imitan lo mismo) y el ARMA(1,1) agrega un parámetro que no aporta: el AIC empeora. Los tres tienen todas sus raíces fuera del **círculo unitario** (*unit circle*, el de radio 1 en el plano de los números complejos) (5,67 y −6,90 en el ARMA(1,1)). Estimar y elegir de verdad es el tema del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html); aquí interesa que **un ARMA pequeño basta** y que sus raíces se pueden mirar.

*Diagrama: **Los parámetros del ARMA(1,1) en un plano.** El cuadrado $|\phi|<1$, $|\theta|<1$ contiene los modelos causales e invertibles. Las franjas laterales son no causales; las de arriba y abajo, no invertibles. La diagonal $\theta=-\phi$ (raya discontinua) es donde los dos polinomios comparten una raíz y el modelo se reduce a ruido blanco. Se marcan el modelo de referencia $(0{,}7;\ 0{,}4)$ y tres modelos que fallan.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-2))

## Causalidad: las raíces de φ fuera del círculo unitario, demostrado

> **Imagínalo así.** El nivel de un río. Un río **causal** lleva solo agua de lluvias que ya cayeron: su nivel de hoy mezcla las lluvias de hoy y de días anteriores, con efecto cada vez menor. Uno **no causal** dependería de las lluvias de mañana. La ecuación puede admitir los dos, y la posición de las raíces decide cuál existe.

Se dice que $\{X_t\}$ es **causal** (*causal*) respecto de $\{Z_t\}$ si existen constantes $\psi_j$ con $\sum_{j\ge0}|\psi_j|<\infty$ y

$$
X_t=\sum_{j=0}^{\infty}\psi_jZ_{t-j}=\psi(B)Z_t,\qquad \psi(z)=\sum_{j\ge0}\psi_jz^j.\tag{5.3}
$$

Es un proceso lineal del cap. 4 que solo usa el presente y el pasado de $Z$. Para demostrar cuándo ocurre hace falta manejar $\phi(B)^{-1}$, es decir, aplicar series de potencias de $B$ a procesos. Este lema dice que se puede, con una condición de sumabilidad.

**Lema 5.3** (filtros absolutamente sumables). Sea $\{Y_t\}$ estacionario y $\sum_{j\ge0}|a_j|<\infty$. Entonces $\sum_{j\ge0}a_jY_{t-j}$ converge en media cuadrática a un proceso estacionario. Si además $\sum_{k\ge0}|b_k|<\infty$, aplicar primero el filtro $b$ y luego el $a$ equivale a aplicar el filtro de coeficientes $c_m=\sum_{j+k=m}a_jb_k$, es decir, el producto de series $a(z)b(z)$.

**Demostración · [Lema 5.3](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-lema-filtro).** Por la estacionariedad, $\|Y_t\|_2=\sqrt{E\,Y_t^2}=c$ no depende de $t$. Para $n<m$, la desigualdad triangular da $\bigl\|\sum_{j=n+1}^{m}a_jY_{t-j}\bigr\|_2\le c\sum_{j=n+1}^{m}|a_j|\to0$: las sumas parciales forman una sucesión de Cauchy en $L^2$, que es completo, y convergen. El límite es estacionario porque sus covarianzas son los límites de las covarianzas de las sumas parciales (el producto interno es continuo), y cada una depende solo de la diferencia de tiempos. Para la composición, $\sum_ja_j\bigl(\sum_kb_kY_{t-j-k}\bigr)$ es una serie doble con $\sum_{j,k}|a_j||b_k|\|Y\|_2<\infty$, que converge absolutamente en $L^2$ y puede reagruparse por $m=j+k$: da $\sum_mc_mY_{t-m}$. $\blacksquare$

∎

**Teorema 5.4** (causalidad). Sean $\phi(z)$ y $\theta(z)$ sin raíces comunes. La ecuación $\phi(B)X_t=\theta(B)Z_t$ tiene una solución estacionaria causal si y solo si

$$
\phi(z)\ne0\quad\text{para todo }|z|\le1 .\tag{5.4}
$$

En ese caso la solución es única, $\psi(z)=\theta(z)/\phi(z)$ y, para cualquier $s$ con $1<s<\min|\text{raíz de }\phi|$, existe $K$ con $|\psi_j|\le K s^{-j}$.

**Demostración · [Teorema 5.4](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-teo-causal).** *Suficiencia.* Sea $r>1$ el menor módulo de las raíces de $\phi$ (hay un número finito y todas tienen módulo mayor que 1). La función $1/\phi(z)$ es analítica en $|z|<r$, de modo que $1/\phi(z)=\sum_{j\ge0}\chi_jz^j$ con radio de convergencia al menos $r$. Si $1<s<r$, la serie converge en $z=s$ y por eso $\chi_js^j\to0$: existe $K_0$ con $|\chi_j|\le K_0s^{-j}$, que es sumable. Se define $\psi(z)=\chi(z)\theta(z)$; como $\theta$ es un polinomio, $\psi_j$ es una combinación finita de los $\chi_{j-i}$ y $|\psi_j|\le Ks^{-j}$. *Existe una solución.* Por el lema, $X_t=\psi(B)Z_t$ es estacionario, y $\phi(B)X_t=\phi(B)\psi(B)Z_t=(\phi\psi)(B)Z_t$. Pero $\phi(z)\psi(z)=\phi(z)\chi(z)\theta(z)=\theta(z)$ como series, de modo que $\phi(B)X_t=\theta(B)Z_t$. *Es la única.* Si $X_t$ es cualquier solución estacionaria, el lema permite aplicar $\chi(B)$ a los dos lados de $\phi(B)X_t=\theta(B)Z_t$. Como $\chi(z)\phi(z)=1$, queda $X_t=\chi(B)\theta(B)Z_t=\psi(B)Z_t$. *Necesidad.* Si $X_t=\sum\psi_jZ_{t-j}$ con $\sum|\psi_j|<\infty$ es solución, entonces $\theta(B)Z_t=\phi(B)X_t=\phi(B)\psi(B)Z_t$. Los dos lados son combinaciones lineales de $Z_t,Z_{t-1},\dots$ con coeficientes sumables. Si $\sum_jc_jZ_{t-j}=\sum_jd_jZ_{t-j}$, entonces $0=E\bigl(\sum(c_j-d_j)Z_{t-j}\bigr)^2=\sigma^2\sum(c_j-d_j)^2$, así que $c_j=d_j$ para todo $j$ (aquí $\sigma^2>0$). Entonces $\theta(z)=\phi(z)\psi(z)$ como series, y como $\psi$ converge absolutamente en $|z|\le1$, la igualdad vale en todo el disco cerrado. Si $\phi(z_0)=0$ con $|z_0|\le1$, también $\theta(z_0)=\phi(z_0)\psi(z_0)=0$, y $\phi$ y $\theta$ tendrían una raíz común, contra la hipótesis. $\blacksquare$

∎

La demostración deja un resultado práctico: **la velocidad con que se apaga la memoria la fija la raíz de $\phi$ más cercana al círculo**, porque los pesos caen como $|z|^{-j}$. Ahí se ve que las raíces complejas dan ciclos y las raíces cercanas al círculo dan memoria larga, como muestran los dos diagramas siguientes.

**Proposición 5.5** (recursión de los pesos ψ). Los pesos de $X_t=\psi(B)Z_t$ satisfacen, con $\theta_0=1$, $\theta_j=0$ si $j>q$ y $\psi_j=0$ si $j<0$,

$$
\psi_j-\sum_{k=1}^{\min(j,p)}\phi_k\,\psi_{j-k}=\theta_j,\qquad j=0,1,2,\dots\tag{5.5}
$$

**Demostración · [Proposición 5.5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-prop-psi).** De $\phi(z)\psi(z)=\theta(z)$ se igualan los coeficientes de $z^j$. A la izquierda, el coeficiente de $z^j$ en el producto es $\psi_j-\phi_1\psi_{j-1}-\cdots-\phi_p\psi_{j-p}$; a la derecha es $\theta_j$. $\blacksquare$

∎

Para el ARMA(1,1) la recursión da $\psi_0=1$, $\psi_1=\phi+\theta$ y $\psi_j=\phi\psi_{j-1}$ para $j\ge2$, es decir $\psi_j=(\phi+\theta)\phi^{j-1}$. Para un AR(2) con raíces complejas $re^{\pm i\omega}$, la suma geométrica en $\phi(z)=(1-ze^{-i\omega}/r)(1-ze^{i\omega}/r)$ da $\psi_j=r^{-j}\sin\bigl((j+1)\omega\bigr)/\sin\omega$: una senoide de periodo $2\pi/\omega$ dentro de una envolvente $r^{-j}$. Con $\phi=(0{,}8;\,-0{,}5)$ las raíces son $0{,}8\pm1{,}166\,i$, de módulo $1{,}414$ y $\omega=0{,}9695$ rad: el ciclo dura $6{,}48$ retardos.

*Diagrama: **Tres autorregresivos y sus raíces.** El de la izquierda tiene raíces complejas fuera del círculo: su autocorrelación ondula con periodo $6{,}48$ y se apaga. El del centro tiene una raíz real en $1{,}053$, apenas fuera: la autocorrelación es $0{,}95^h$, memoria larga. El de la derecha tiene la raíz en $0{,}833$, dentro del círculo: no hay solución causal estacionaria.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-3))

*Diagrama: **Los pesos ψ caen como la raíz al exponente −j.** Un AR(1) con raíz en $2$, el ARMA(1,1) de referencia ($\phi=0{,}7$, $\theta=0{,}4$, raíz $1{,}43$) y un AR(1) con raíz en $1{,}053$ tardan 7, 15 y 90 retardos en bajar del 1 %. El del centro es un ARMA(1,1) y no un AR(1): sus pesos son $1{,}1\cdot0{,}7^{j-1}$, y un AR(1) con esa misma raíz tardaría 13. La curva discontinua es la cota $Ks^{-j}$ de la demostración.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-4))

> **Laboratorio interactivo: Arrastra las raíces del polinomio AR en el plano complejo y mira cómo cambia la serie: raíces complejas dan ciclos, raíces cerca del círculo dan memoria larga**
>
> Un AR(2) se define por sus dos raíces. Arrástralas en el plano (o usa los deslizadores): el módulo y el argumento de un par complejo, o dos raíces reales. Debajo se ven la serie simulada de 200 valores (semilla 2026), su autocorrelación y su autocorrelación parcial, teóricas y muestrales. ¿Qué ángulo da un ciclo de 12 retardos? ¿Qué le pasa a la serie cuando el módulo baja hacia 1? ¿Y cuando la raíz cruza el círculo?
>
> Arrastra una raíz en el plano (en el celular, con el dedo) o usa los deslizadores. Con el par complejo, el ángulo fija el periodo del ciclo y el módulo fija cuánto tarda en apagarse. La serie usa siempre las mismas 800 normales de la semilla: solo cambian los coeficientes.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-lab-1

**Lo que pasa con las raíces que no cumplen.** Si $\phi$ tiene una raíz sobre el círculo (por ejemplo, $\phi=1$ en el AR(1): el paseo al azar), no hay solución estacionaria: es el tema del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html). Si tiene una raíz **dentro** y ninguna sobre el círculo, el teorema de existencia de Brockwell y Davis (que aquí se enuncia sin demostrar) da todavía una solución estacionaria única, pero **no causal**: depende de choques futuros. El AR(1) con $|\phi|>1$ del cap. 4 es el caso más sencillo. En esa situación no se pierde nada: la sección 7 prueba que existe un ARMA causal con exactamente la misma autocovarianza. Por eso la causalidad es una forma de **escribir** el modelo, y no una limitación de lo que se puede modelar.

## Invertibilidad: las raíces de θ fuera del círculo unitario

> **Imagínalo así.** Escuchar el eco para reconstruir el grito. Lo que se observa es la serie $X$ (el eco); lo que se quisiera conocer son los choques $Z$ (el grito). El modelo es **invertible** si el grito se puede reconstruir exactamente con el eco que ya se escuchó, sumando los ecos pasados con pesos que se apagan. Si los pesos crecen, cada error de reconstrucción se amplifica y el grito es imposible de recuperar.

Se dice que el proceso es **invertible** (*invertible*) si existen constantes $\pi_j$ con $\sum|\pi_j|<\infty$ y

$$
Z_t=\sum_{j=0}^{\infty}\pi_jX_{t-j}=\pi(B)X_t,\qquad \pi_0=1 .\tag{5.6}
$$

Es el espejo de la causalidad: ahora el ruido se escribe con el pasado de la serie. Con $\pi(B)X_t=Z_t$, el modelo es un AR de orden infinito.

**Teorema 5.6** (invertibilidad). Sea $\{X_t\}$ un proceso estacionario con $\phi(B)X_t=\theta(B)Z_t$, sin raíces comunes. Si $\theta(z)\ne0$ para todo $|z|\le1$, el proceso es invertible, con $\pi(z)=\phi(z)/\theta(z)$. Si $X_t$ es además causal, la condición también es necesaria.

**Demostración · [Teorema 5.6](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-teo-invert).** *Suficiencia.* Es el argumento de la causalidad con los papeles de $X$ y $Z$ intercambiados. Como $\theta$ no se anula en $|z|\le1$, $1/\theta(z)=\sum\kappa_jz^j$ con $|\kappa_j|\le Ks^{-j}$ para algún $s>1$. El lema permite aplicar $\kappa(B)$ a los dos lados de $\phi(B)X_t=\theta(B)Z_t$ (ahora el proceso que se filtra es $X$, estacionario por hipótesis): $\kappa(B)\phi(B)X_t=\kappa(B)\theta(B)Z_t=Z_t$. Por tanto $Z_t=\pi(B)X_t$ con $\pi=\kappa\phi$, que es sumable por ser $\phi$ un polinomio. *Necesidad si $X$ es causal.* Entonces $X_t=\psi(B)Z_t$, y si $Z_t=\pi(B)X_t$, queda $Z_t=\pi(B)\psi(B)Z_t$. Por la unicidad de coeficientes de la sección 2, $\pi(z)\psi(z)=1$ en $|z|\le1$; en particular $\psi(z)\ne0$ allí. Como $\theta(z)=\phi(z)\psi(z)$, si $\theta(z_0)=0$ con $|z_0|\le1$ se anularía $\phi(z_0)\psi(z_0)$ con $\psi(z_0)\neq0$, es decir, $\phi(z_0)=0$, otra vez una raíz común. $\blacksquare$

∎

Los pesos $\pi_j$ salen de $\pi(z)\theta(z)=\phi(z)$, igual que los $\psi_j$:

$$
\pi_j+\sum_{k=1}^{\min(j,q)}\theta_k\pi_{j-k}=-\phi_j,\qquad j\ge1,\ \ \pi_0=1,\ \ \phi_j=0\text{ si }j>p .\tag{5.7}
$$

En un MA(1), $\pi_j=(-\theta)^j$. En el ARMA(1,1) con $\phi=0{,}7$ y $\theta=0{,}4$, $\pi_j=-(\phi+\theta)(-\theta)^{j-1}$: $1$; $-1{,}1$; $0{,}44$; $-0{,}176$; $0{,}0704$…

**Para qué sirve.** La invertibilidad hace que la innovación $Z_t$ sea una función del pasado observado, y de eso cuelgan el pronóstico (cap. 11: el error de predicción a un paso **es** $Z_{t+1}$) y la verosimilitud (cap. 10). Además tiene un efecto sobre qué modelo se llama «el» modelo, que muestra esta proposición.

**Proposición 5.7** (dos MA(1) con la misma autocorrelación). Sea $X_t=Z_t+\theta Z_{t-1}$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$ y $\theta\ne0$. Entonces $\gamma(0)=\sigma^2(1+\theta^2)$, $\gamma(1)=\sigma^2\theta$ y $\rho(1)=\theta/(1+\theta^2)$. El proceso $X'_t=Z'_t+\theta^{-1}Z'_{t-1}$ con $Z'_t\sim\mathrm{RB}(0,\sigma^2\theta^2)$ tiene **la misma** autocovarianza. Si $|\theta|<1$, el primero es invertible y el segundo no.

**Demostración · [Proposición 5.7](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-prop-dos-ma).** Para el primero, $\gamma(0)=\sigma^2(1+\theta^2)$, $\gamma(1)=E(Z_t+\theta Z_{t-1})(Z_{t-1}+\theta Z_{t-2})=\theta\sigma^2$ y $\gamma(h)=0$ si $h\ge2$. Para el segundo, con $\theta'=1/\theta$ y $\sigma'^2=\sigma^2\theta^2$: $\gamma'(0)=\sigma^2\theta^2(1+\theta^{-2})=\sigma^2(\theta^2+1)$ y $\gamma'(1)=\sigma^2\theta^2\cdot\theta^{-1}=\sigma^2\theta$. Las dos autocovarianzas coinciden en todos los retardos. La raíz de $1+\theta z$ es $-1/\theta$ y la de $1+\theta^{-1}z$ es $-\theta$: una está fuera del círculo si la otra está dentro. $\blacksquare$

∎

Con $\theta=0{,}5$ y $\sigma^2=1$, y con $\theta=2$ y $\sigma^2=0{,}25$, las dos tienen $\gamma(0)=1{,}25$ y $\rho(1)=0{,}4$. **Ningún correlograma, de ninguna cantidad de datos, puede distinguirlos**: el modelo, visto solo por sus segundos momentos, no está identificado. La convención es elegir el invertible, el de $|\theta|<1$. Con el otro, la reconstrucción de $Z$ a partir de $X$ se dispara, como se ve en el laboratorio.

*Diagrama: **Dos MA(1), una misma autocorrelación.** El modelo A (raíz en $-2$) y el B (raíz en $-0{,}5$) tienen $\gamma(0)=1{,}25$ y $\rho(1)=0{,}4$. Abajo, los pesos $\pi_j$ de la inversión: en A valen $(-0{,}5)^j$ y se apagan; en B valen $(-2)^j$ y crecen sin límite.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-5))

> **Laboratorio interactivo: Dos MA(1) con θ y 1/θ: mira que tienen la misma autocorrelación, compara sus series y elige la invertible**
>
> Dos modelos MA(1), A y B, uno con $\theta$ y otro con $1/\theta$ y la varianza ajustada. Mueve $\theta$ y compara sus series simuladas con la misma semilla, sus autocorrelaciones teóricas (idénticas) y las muestrales. Apuesta cuál es el invertible y pulsa para comprobar: se muestra el error de reconstruir el ruido a partir de la serie con la recursión $\hat Z_t=X_t-\theta\hat Z_{t-1}$. ¿Cuál se apaga y cuál se dispara? ¿Cambia algo con otra semilla?
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-lab-4

## Raíces comunes y redundancia de parámetros

> **Imagínalo así.** Una receta con un paso que se deshace al siguiente: «bate las claras» y, más abajo, «deja reposar hasta que se desbaten». Los dos pasos están en el papel, pero el pastel sale igual que sin ellos. Un factor común en $\phi$ y en $\theta$ es ese par de pasos que se anulan.

Supóngase $\phi(z)=c(z)\tilde\phi(z)$ y $\theta(z)=c(z)\tilde\theta(z)$ con $c(z)\ne0$ en $|z|\le1$. La solución causal del primero tiene $\psi(z)=\theta(z)/\phi(z)=\tilde\theta(z)/\tilde\phi(z)$: es **la misma** que la del ARMA más pequeño $\tilde\phi(B)X_t=\tilde\theta(B)Z_t$. El factor común no agrega nada a la ley del proceso. Por ejemplo,

$$
(1-0{,}5B)(1-0{,}4B)X_t=(1-0{,}5B)Z_t\quad\Longrightarrow\quad(1-0{,}4B)X_t=Z_t,\tag{5.8}
$$

un AR(1) con $\phi=0{,}4$: $\phi(z)=1-0{,}9z+0{,}2z^2$ tiene raíces $2$ y $2{,}5$, $\theta(z)=1-0{,}5z$ tiene la raíz $2$, y los pesos de los dos modelos son idénticos ($1$; $0{,}4$; $0{,}16$; $0{,}064$…).

La consecuencia más clara es el ARMA(1,1) con $\theta=-\phi$: las raíces $1/\phi$ y $-1/\theta$ coinciden, $\psi_1=\phi+\theta=0$ y $\psi_j=\phi\psi_{j-1}=0$ para $j\ge2$, de modo que $X_t=Z_t$. Un modelo de tres parámetros resulta ser ruido blanco, y la autocorrelación en el primer retardo,

$$
\rho(1)=\frac{(\phi+\theta)(1+\phi\theta)}{1+2\phi\theta+\theta^2},\tag{5.9}
$$

vale cero a lo largo de toda la diagonal del plano de parámetros.

*Diagrama: **Un factor común se cancela.** Arriba, el ARMA(2,1) de la ecuación [(5.8)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-comun) se reduce al AR(1). Abajo, $\rho(1)$ del ARMA(1,1) con $\phi=0{,}7$ en función de $\theta$: se anula en $\theta=-0{,}7$, y en la tabla de la derecha se ve cómo se debilita al acercarse.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-6))

**Observación 5.8** (qué pasa si el factor común está sobre el círculo). Con el factor $1-B$ la ecuación $(1-B)X_t=(1-B)Z_t$ la cumple $X_t=Z_t+D$ para **cualquier** variable aleatoria $D$ de varianza finita: hay infinitas soluciones estacionarias y el modelo no está determinado. Por eso la definición exige polinomios sin factores comunes.

**Consecuencias para quien modela.** Primero, los parámetros no están identificados sobre la diagonal $\theta=-\phi$: la misma ley corresponde a todo $\phi$. Segundo, cerca de la diagonal el modelo existe pero sus parámetros se estiman muy mal: con $\phi=0{,}7$ y $n=200$, desde $\theta\approx-0{,}58$ el $\rho(1)$ teórico cae bajo la banda $\pm1{,}96/\sqrt{200}=\pm0{,}1386$ y los datos no distinguen el ARMA de un ruido blanco; la verosimilitud es casi plana a lo largo del valle y los errores estándar se disparan (cap. 10). Tercero, la regla práctica: **no se aumentan $p$ y $q$ a la vez**. Si un ARMA(2,1) y un ARMA(1,0) ajustan igual, se queda el pequeño.

> **Laboratorio interactivo: Haz coincidir una raíz del AR con una del MA y mira cómo el ARMA(1,1) se vuelve ruido blanco**
>
> Mueve $\phi$ y $\theta$ de un ARMA(1,1). En una recta se ven la raíz de $\phi(z)$ (en $1/\phi$) y la de $\theta(z)$ (en $-1/\theta$); abajo, la serie $X$ sobre el mismo ruido $Z$, la autocorrelación teórica y la muestral, y $\rho(1)$ como función de $\theta$. ¿Qué $\theta$ hace coincidir las raíces con $\phi=0{,}7$? ¿Qué tan cerca de ese valor se pierde la estructura con 200 datos?
>
> Fija φ = 0,7 y baja θ hasta −0,7: la raíz de φ(z), en 1/φ, y la de θ(z), en −1/θ, se montan una sobre otra, y la serie X queda pegada al ruido Z. Sube φ cerca de 1: aun con θ lejos de −φ, el ARMA se parece al AR(1) puro, y con θ cerca de −φ casi desaparece la estructura.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-lab-2

## Cálculo de la autocovarianza de un ARMA(p, q)

Hay dos caminos. El primero ya se conoce del cap. 4: $\gamma(h)=\sigma^2\sum_{j}\psi_j\psi_{j+h}$, una suma infinita que converge geométricamente y se corta cuando los términos son despreciables. Es fácil de programar, pero no da una fórmula cerrada. El segundo, las **ecuaciones de autocovarianza** (*autocovariance equations*), convierte el problema en un sistema pequeño más una recursión.

**Proposición 5.9** (ecuaciones de la autocovarianza). Sea $\{X_t\}$ un ARMA(p, q) causal con media 0, $m=\max(p,q+1)$, $\theta_0=1$ y $\psi_j=0$ para $j<0$. Entonces

$$
\begin{aligned}
\gamma(k)-\sum_{i=1}^{p}\phi_i\,\gamma(k-i)&=\sigma^2\sum_{j=k}^{q}\theta_j\,\psi_{j-k}, &&0\le k<m,\\
\gamma(k)-\sum_{i=1}^{p}\phi_i\,\gamma(k-i)&=0, &&k\ge m,
\end{aligned}\tag{5.10}
$$

donde la suma de la derecha es vacía si $k>q$ y $\gamma(-h)=\gamma(h)$.

**Demostración · [Proposición 5.9](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-prop-acov).** Se multiplica $X_t-\sum_i\phi_iX_{t-i}=\sum_j\theta_jZ_{t-j}$ por $X_{t-k}$ y se toma esperanza. A la izquierda queda $\gamma(k)-\sum_i\phi_i\gamma(k-i)$. A la derecha, $\sum_{j=0}^{q}\theta_jE[Z_{t-j}X_{t-k}]$. Como $X_{t-k}=\sum_l\psi_lZ_{t-k-l}$ solo contiene choques de los instantes $t-k$ y anteriores, $Z_{t-j}$ no está correlacionado con $X_{t-k}$ cuando $t-j>t-k$, o sea $j<k$. Para $j\ge k$, el único choque común es $Z_{t-j}=Z_{t-k-l}$ con $l=j-k$, así que $E[Z_{t-j}X_{t-k}]=\sigma^2\psi_{j-k}$. Queda $\sigma^2\sum_{j=k}^q\theta_j\psi_{j-k}$, que es $0$ si $k>q$. Desde $k=q+1$ la suma de la derecha es vacía; el umbral $m=\max(p,q+1)$ separa las ecuaciones donde la derecha puede valer algo de las que son recursión pura. $\blacksquare$

∎

Las ecuaciones con $k=0,1,\dots,\max(p,q)$ son un sistema lineal de $\max(p,q)+1$ ecuaciones en las incógnitas $\gamma(0),\dots,\gamma(\max(p,q))$ (los retardos negativos se reflejan), que se resuelve con `numpy.linalg.solve`; después sigue la recursión del AR puro. **Para el ARMA(1,1)** el sistema es de $2\times2$ y se resuelve a mano. Con $\psi_1=\phi+\theta$, las ecuaciones con $k=0$ y $k=1$ son

$$
\gamma(0)-\phi\gamma(1)=\sigma^2\bigl(1+\theta(\phi+\theta)\bigr),\qquad \gamma(1)-\phi\gamma(0)=\sigma^2\theta .
$$

Sustituyendo $\gamma(1)=\phi\gamma(0)+\sigma^2\theta$ en la primera, $\gamma(0)(1-\phi^2)=\sigma^2(1+2\phi\theta+\theta^2)$, y de ahí

$$
\gamma(0)=\sigma^2\,\frac{1+2\phi\theta+\theta^2}{1-\phi^2},\qquad
\gamma(1)=\sigma^2\,\frac{(\phi+\theta)(1+\phi\theta)}{1-\phi^2},\qquad
\gamma(k)=\phi\,\gamma(k-1)\ \ (k\ge2).\tag{5.11}
$$

Con $\phi=0{,}7$, $\theta=0{,}4$ y $\sigma^2=1$: $\gamma(0)=3{,}3725$, $\gamma(1)=2{,}7608$, y después $1{,}9325$; $1{,}3528$; $0{,}9469$; $0{,}6629$… La autocorrelación es $\rho(1)=0{,}8186$ y $\rho(h)=0{,}8186\cdot0{,}7^{h-1}$. **Es un AR(1) a partir del segundo retardo**: el primer retardo lo corrige el promedio móvil. Con $\phi=0$ las fórmulas dan las del MA(1), $\gamma(0)=\sigma^2(1+\theta^2)$ y $\gamma(1)=\sigma^2\theta$, y con $\theta=0$ las del AR(1), $\gamma(0)=\sigma^2/(1-\phi^2)$. En general, la solución es una mezcla de $\xi^{-h}$ sobre las raíces $\xi$ de $\phi$ (con senoides amortiguadas si son complejas), con coeficientes fijados por las primeras ecuaciones. Todo se comprueba con `arma_acovf` de `statsmodels`.

*Diagrama: **Autocovarianza del ARMA(1,1) por las ecuaciones.** Los pesos $\psi$, las dos primeras ecuaciones, el sistema de $2\times2$ y la recursión. A la derecha, el valor que sale en cada retardo y el camino alterno por la suma de productos.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-7))

> **Laboratorio interactivo: La autocovarianza de un ARMA(1,1) paso a paso: la recursión de los coeficientes ψ y la suma que da cada autocovarianza, término a término**
>
> Elige $\phi$, $\theta$, $\sigma^2$ y el retardo $h$. La tabla calcula los pesos $\psi_j$ por la recursión y los suma, término a término, en $\gamma(h)=\sigma^2\sum\psi_j\psi_{j+h}$: cada botón agrega términos y la suma acumulada se acerca al valor exacto que dan las ecuaciones y la recursión $\gamma(k)=\phi\gamma(k-1)$. ¿Cuántos términos hacen falta con $\phi=0{,}5$? ¿Y con $\phi=0{,}95$?
>
> Cada autocovarianza es una suma infinita de productos de pesos ψ; la suma se agrega término a término y se acerca al valor exacto que dan las dos ecuaciones y la recursión γ(k) = φγ(k − 1). Con φ cerca de 1 la suma tarda mucho: los pesos casi no decaen.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-lab-3

### Práctica (en la terminal): Calcula con NumPy las raíces de $\phi(z)$ y $\theta(z)$ de seis modelos, compáralas con `ArmaProcess.isstationary` e `isinvertible`, y repite el análisis con el resto de la demanda

Vas a revisar seis modelos (un AR(2) de ciclos, el ARMA(1,1) de referencia, un AR(1) no causal, un MA(1) no invertible, el ARMA(2,1) con raíz común y un AR(1) casi sobre el círculo), a comprobar la fórmula de la autocovarianza del ARMA(1,1) y a ajustar un ARMA al resto de la demanda. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así y baja los datos:

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

Si ya la tienes, solo entra en la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. Guarda este programa como `raices_arma.py` en la carpeta.

```
"""Raíces de φ(z) y θ(z) de varios modelos ARMA y su comparación con ArmaProcess.isstationary e isinvertible.
Uso: python raices_arma.py   (en la carpeta series, con el entorno activado; escribe raices_arma.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.arima_process import ArmaProcess
from statsmodels.tsa.seasonal import STL

from series import demanda

warnings.filterwarnings("ignore")

def raices(c):
    """Raíces de 1 + c1 z + c2 z² + …  (np.roots quiere el coeficiente de mayor grado primero)."""
    return np.roots(np.r_[1.0, c][::-1]) if len(c) else np.array([])

# modelo: (φ1, …, φp), (θ1, …, θq), con φ(z) = 1 − φ1 z − … y θ(z) = 1 + θ1 z + …
modelos = {
    "A  AR(2) de ciclos": ([0.8, -0.5], []),
    "B  ARMA(1,1) de referencia": ([0.7], [0.4]),
    "C  AR(1) con phi = 1,2": ([1.2], []),
    "D  MA(1) con theta = 2": ([], [2.0]),
    "E  ARMA(2,1) redundante": ([0.9, -0.2], [-0.5]),
    "F  AR(1) con phi = 0,98": ([0.98], []),
}
print("1. Raíces de los dos polinomios y las dos preguntas de statsmodels")
fig, ejes = plt.subplots(2, 3, figsize=(11, 7))
for (nombre, (phi, theta)), ax in zip(modelos.items(), ejes.ravel()):
    zar, zma = raices(-np.array(phi, float)), raices(np.array(theta, float))
    mia_ar = bool(np.all(np.abs(zar) > 1))          # causal: todas las raíces de φ fuera del círculo
    mia_ma = bool(np.all(np.abs(zma) > 1))          # invertible: todas las raíces de θ fuera
    proc = ArmaProcess(np.r_[1, -np.array(phi, float)], np.r_[1, np.array(theta, float)])   # ar = [1, −φ1, …], ma = [1, θ1, …]
    assert mia_ar == proc.isstationary and mia_ma == proc.isinvertible
    print(f"  {nombre:28s} |z| de phi: {np.round(np.abs(zar), 3)}  |z| de theta: {np.round(np.abs(zma), 3)}"
          f"  causal: {mia_ar!s:5}  invertible: {mia_ma!s:5}")
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color="gray")
    ax.scatter(zar.real, zar.imag, s=70, color="tab:blue", label="raíces de φ")
    ax.scatter(zma.real, zma.imag, s=70, marker="s", color="tab:orange", label="raíces de θ")
    ax.axhline(0, color="lightgray", lw=0.8)
    ax.axvline(0, color="lightgray", lw=0.8)
    ax.set_xlim(-3, 3)
    ax.set_ylim(-3, 3)
    ax.set_aspect("equal")
    ax.set_title(nombre, fontsize=9)
ejes[0, 0].legend(fontsize=8, loc="lower left")
plt.tight_layout()
plt.savefig("raices_arma.png", dpi=130)
plt.show()

print("\n2. El modelo E tiene una raíz común: los pesos psi son los de un AR(1) con phi = 0,4")
pe = ArmaProcess([1, -0.9, 0.2], [1, -0.5])
print("  psi del ARMA(2,1):", np.round(pe.arma2ma(8), 4))
print("  psi del AR(1) 0,4: ", np.round(ArmaProcess([1, -0.4], [1]).arma2ma(8), 4))

print("\n3. Autocovarianza del ARMA(1,1) del modelo B: fórmula cerrada contra ArmaProcess.acovf")
phi, th, s2 = 0.7, 0.4, 1.0
g0 = s2 * (1 + 2 * phi * th + th ** 2) / (1 - phi ** 2)
g1 = s2 * (phi + th) * (1 + phi * th) / (1 - phi ** 2)
g = np.r_[g0, g1 * phi ** np.arange(0, 7)]
print("  fórmula:     ", np.round(g, 4))
print("  statsmodels: ", np.round(ArmaProcess([1, -phi], [1, th]).acovf(8), 4))
print("  rho(1) =", round(g1 / g0, 4), "  autocorrelación parcial:", np.round(ArmaProcess([1, -phi], [1, th]).pacf(6)[1:], 4))

print("\n4. Con la demanda: el resto de la descomposición STL del logaritmo (cap. 2) y un ARMA ajustado")
resto = STL(np.log(demanda()), period=12, robust=True).fit().resid
for orden in [(1, 0, 0), (0, 0, 1), (1, 0, 1)]:
    m = ARIMA(resto, order=orden, trend="n").fit()
    par = np.round(m.params.values[:-1], 4)
    p = ArmaProcess(np.r_[1, -m.arparams], np.r_[1, m.maparams])
    print(f"  ARMA{orden[0], orden[2]}: parámetros {par}  AIC {m.aic:.2f}  raíces AR {np.round(np.abs(p.arroots), 2)}  "
          f"raíces MA {np.round(np.abs(p.maroots), 2)}  causal {p.isstationary}  invertible {p.isinvertible}")
```

2. Córrelo.

```
python raices_arma.py
```

Qué observar: que `isstationary` e `isinvertible` coinciden en los seis modelos con «todas las raíces tienen módulo mayor que 1» (la instrucción `assert` lo exige y no falla): C no es causal (raíz de módulo $0{,}833$), D no es invertible (módulo $0{,}5$), F es causal con una raíz de $1{,}02$ casi sobre el círculo. Que en E la raíz de $\theta$ (módulo 2) es una de las dos de $\phi$ y que los pesos $\psi$ del ARMA(2,1) coinciden con los del AR(1) de $\phi=0{,}4$ (la redundancia de la sección 4). Que la fórmula del ARMA(1,1) da $3{,}3725$; $2{,}7608$; $1{,}9325$… igual que `acovf`. Y que sobre el resto de la demanda el AR(1) (AIC $-1\,525{,}92$) y el MA(1) casi empatan y el ARMA(1,1) no mejora ($-1\,524{,}42$). La figura queda en `raices_arma.png`, con las raíces de $\phi$ (círculos) y de $\theta$ (cuadrados) dentro y fuera del círculo unitario.

## Cálculo de la autocorrelación parcial

La **autocorrelación parcial** (*partial autocorrelation*) $\phi_{hh}$ se definió en el cap. 3: es el último coeficiente del mejor predictor lineal de $X_{h+1}$ con $X_h,\dots,X_1$, o la correlación entre $X_{h+1}$ y $X_1$ una vez quitada la influencia lineal de lo que hay en medio. Para calcularla desde $\rho$ no hace falta nada nuevo: se resuelven las ecuaciones de predicción $\Gamma_h\boldsymbol\phi_h=\boldsymbol\gamma_h$ del cap. 3 y se toma la última componente. Con $h=1$, $\phi_{11}=\rho(1)$. Con $h=2$ el sistema es de $2\times2$:

$$
\begin{pmatrix}1&\rho(1)\\ \rho(1)&1\end{pmatrix}\begin{pmatrix}\phi_{21}\\ \phi_{22}\end{pmatrix}=\begin{pmatrix}\rho(1)\\ \rho(2)\end{pmatrix}
\ \Longrightarrow\ \phi_{22}=\frac{\rho(2)-\rho(1)^2}{1-\rho(1)^2},\tag{5.12}
$$

porque eliminando $\phi_{21}$ entre las dos filas queda $\phi_{22}(1-\rho(1)^2)=\rho(2)-\rho(1)^2$. Para órdenes mayores se usa la recursión de Durbin-Levinson, que obtiene el orden $k$ del $k-1$:

$$
\phi_{kk}=\frac{\rho(k)-\sum_{j=1}^{k-1}\phi_{k-1,j}\,\rho(k-j)}{1-\sum_{j=1}^{k-1}\phi_{k-1,j}\,\rho(j)},\qquad \phi_{kj}=\phi_{k-1,j}-\phi_{kk}\,\phi_{k-1,k-j}.\tag{5.13}
$$

El algoritmo se demuestra en el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html); aquí se usa para calcular.

*Diagrama: **La parcial como diagonal de una tabla.** Cada fila $k$ es el predictor óptimo con $k$ pasados del ARMA(1,1) de $\phi=0{,}7$, $\theta=0{,}4$; el último coeficiente de cada fila es $\phi_{kk}$. A la derecha, la autocorrelación parcial: $0{,}8186$; $-0{,}2943$; $0{,}1159$; $-0{,}0462$; $0{,}0185$… alterna de signo y decae sin cortarse.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-8))

**Cómo se comporta en cada modelo.** En el AR($p$) la parcial se anula después de $p$ (cap. 3): el AR(2) con $\phi=(0{,}8;\,-0{,}5)$ tiene $\phi_{11}=\rho(1)=0{,}5333$, $\phi_{22}=\phi_2=-0{,}5$ y $\phi_{hh}=0$ para $h\ge3$. En un MA invertible **no se anula**: el modelo es un AR de orden infinito, $X_t=-\sum_{j\ge1}\pi_jX_{t-j}+Z_t$, y ningún predictor finito lo representa del todo. En el MA(1) se obtiene, por Durbin-Levinson,

$$
\phi_{hh}=-\frac{(-\theta)^h(1-\theta^2)}{1-\theta^{2(h+1)}},\tag{5.14}
$$

que con $\theta=0{,}5$ da $0{,}4$; $-0{,}1905$; $0{,}0941$; $-0{,}0469$ (el caso $h=2$ se demuestra en un ejercicio). Decae como $|\theta|^h$: más despacio cuanto más cerca de 1 está $\theta$, es decir, cuanto más cerca del círculo está la raíz de $\theta$. En el ARMA($p,q$) con $q\ge1$ la parcial tampoco se corta, y decae a ritmo exponencial fijado por las raíces de $\theta$: en el ARMA(1,1) de referencia el cociente $\phi_{h+1,h+1}/\phi_{hh}$ se acerca a $-0{,}4=-\theta$, el inverso de la raíz $-2{,}5$ de $\theta$. Es un resultado conocido de la teoría de procesos invertibles que se enuncia sin demostrar.

*Diagrama: **El cuadro de los patrones.** Autocorrelación y parcial teóricas (retardos 1 a 12) de un AR(2), un MA(2) y un ARMA(1,1). Cada corte brusco identifica un orden; la caída gradual indica que esa parte del modelo es «infinita».* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-9))

Este cuadro es la base de la identificación de [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html): con una serie real las barras no son exactas, hay que compararlas con las bandas $\pm1{,}96/\sqrt n$, y un ARMA mixto casi nunca se identifica a simple vista. Por eso se usan además criterios de información (cap. 10).

## La función generadora de autocovarianzas

La **función generadora de autocovarianzas** (*autocovariance generating function*) reúne todas las autocovarianzas en una sola expresión,

$$
G(z)=\sum_{h=-\infty}^{\infty}\gamma(h)\,z^h .\tag{5.15}
$$

Es una serie de Laurent (con potencias positivas y negativas) y el coeficiente de $z^h$ es $\gamma(h)$. Para el MA(1), $G(z)=\sigma^2\bigl[\theta z^{-1}+(1+\theta^2)+\theta z\bigr]$.

**Teorema 5.10** (función generadora de un ARMA causal). Si $\{X_t\}$ es un ARMA causal con pesos $|\psi_j|\le Ks^{-j}$ ($s>1$), la serie $G(z)$ converge absolutamente en la corona $s^{-1}<|z|<s$ y

$$
G(z)=\sigma^2\,\psi(z)\,\psi(z^{-1})=\sigma^2\,\frac{\theta(z)\,\theta(z^{-1})}{\phi(z)\,\phi(z^{-1})} .\tag{5.16}
$$

**Demostración · [Teorema 5.10](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#st05-teo-G).** Por el cap. 4, $\gamma(h)=\sigma^2\sum_{j\ge0}\psi_j\psi_{j+h}$ para $h\ge0$ y $\gamma(-h)=\gamma(h)$. Con $\psi_j=0$ para $j<0$, $\gamma(h)=\sigma^2\sum_{j}\psi_j\psi_{j+h}$ vale para todo entero $h$. Entonces

$$
G(z)=\sigma^2\sum_{h}\sum_{j}\psi_j\psi_{j+h}z^h=\sigma^2\sum_{j}\sum_{k}\psi_j\psi_kz^{k-j}=\sigma^2\Bigl(\sum_k\psi_kz^k\Bigr)\Bigl(\sum_j\psi_jz^{-j}\Bigr),
$$

donde se cambió $k=j+h$. El reordenamiento es legítimo porque $\sum_{j,k}|\psi_j||\psi_k||z|^{k-j}$ converge cuando $\psi(z)$ y $\psi(z^{-1})$ convergen absolutamente, es decir, para $|z|<s$ y $|z|>s^{-1}$. La segunda igualdad es $\psi=\theta/\phi$. $\blacksquare$

∎

Dos consecuencias. La primera: **la autocovarianza es el desarrollo de $G$**. La segunda justifica la convención del capítulo. En un factor del numerador del tipo $(1-z/z_0)$, con raíz real $z_0$ de módulo menor que 1,

$$
\Bigl(1-\frac{z}{z_0}\Bigr)\Bigl(1-\frac{1}{zz_0}\Bigr)=\frac{1}{z_0^{2}}\,(1-zz_0)\Bigl(1-\frac{z_0}{z}\Bigr),\tag{5.17}
$$

que se comprueba sacando $-z/z_0$ del primer factor y $-1/(zz_0)$ del segundo. El lado derecho es el mismo factor con la raíz $1/z_0$, de módulo mayor que 1, multiplicado por $1/z_0^2$. **Reflejar una raíz de dentro hacia fuera del círculo no cambia $G$ si se multiplica $\sigma^2$ por $1/|z_0|^2$.** (Un par de raíces complejas conjugadas se refleja igual, factor por factor.) Lo mismo vale para las raíces de $\phi$, que están en el denominador, pero allí $\sigma^2$ se multiplica por $|z_0|^2$ (el ejercicio 6 lo calcula en un AR(1)). De ahí:

**Corolario 5.11** (siempre hay una representación causal e invertible). Si $\{X_t\}$ es un ARMA estacionario cuyos polinomios no tienen raíces sobre el círculo unitario, existe un ARMA causal e invertible, con otra varianza de ruido, con la misma función generadora y, por tanto, la misma autocovarianza.

La prueba es aplicar [(5.17)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-reflexion) a cada raíz que esté dentro. Es lo que ya se vio con el MA(1): $\theta=2$ y $\sigma^2=0{,}25$ equivalen a $\theta=0{,}5$ y $\sigma^2=1$ (la raíz $-0{,}5$ se refleja en $-2$ y $\sigma^2$ se multiplica por $1/0{,}25=4$). Por eso los programas de estimación imponen las dos condiciones (`enforce_stationarity` y `enforce_invertibility` en `ARIMA` de `statsmodels`) sin perder generalidad. Y una última observación: con $z=e^{-i\lambda}$, $G(e^{-i\lambda})/2\pi$ es la **densidad espectral** (*spectral density*), el objeto del [cap. 6](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html); la reflexión de raíces es también la **factorización espectral** (*spectral factorization*) que lleva de una densidad dada a su modelo invertible.

*Diagrama: **La generadora y la reflexión de raíces.** A la izquierda, el plano de $z$ con la corona de convergencia $0{,}7<|z|<1{,}43$ del ARMA(1,1) de referencia y la reflexión de una raíz de $-0{,}5$ a $-2$. A la derecha, la cadena $G=\sum\gamma(h)z^h=\sigma^2\psi(z)\psi(1/z)=\sigma^2\theta\theta/\phi\phi$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#05-diagrama-10))

> **En la práctica.** **Dónde viven las raíces.** `statsmodels.tsa.arima_process.ArmaProcess` recibe los polinomios como `ar=[1, -φ₁, …]` y `ma=[1, θ₁, …]` (la misma convención de este capítulo), y de ahí salen `arroots`, `maroots`, `isstationary`, `isinvertible`, `arma2ma` (los $\psi$), `acf`, `pacf` y `generate_sample`. La función `arma_acovf` resuelve las ecuaciones de autocovarianza. En R, `ARMAacf` y `polyroot` hacen lo mismo y `stats::arima` usa el mismo signo $+\theta$ para el promedio móvil. `statsmodels.tsa.arima.model.ARIMA` y `forecast::auto.arima` imponen por defecto causalidad e invertibilidad al estimar: una búsqueda automática nunca devuelve una raíz dentro del círculo.

## Ejercicios

**Ejercicio 5.1** ★☆☆. Decide si cada proceso es causal y si es invertible, hallando las raíces: (a) $X_t-0{,}5X_{t-1}=Z_t+0{,}3Z_{t-1}$; (b) $X_t=Z_t-1{,}5Z_{t-1}$; (c) $X_t-1{,}2X_{t-1}=Z_t$; (d) $X_t-0{,}2X_{t-1}-0{,}48X_{t-2}=Z_t$.

**Pista.** Escribe $\phi(z)$ y $\theta(z)$ y busca dónde se anulan. En (d), factoriza $1-0{,}2z-0{,}48z^2$.

**Solución.** (a) $\phi(z)=1-0{,}5z$ tiene raíz $2$ y $\theta(z)=1+0{,}3z$ tiene raíz $-3{,}33$: causal e invertible. (b) No hay parte AR (causal); $\theta(z)=1-1{,}5z$ tiene raíz $0{,}667$, dentro del círculo: no invertible. (c) $\phi(z)=1-1{,}2z$ tiene raíz $0{,}833$: no causal (es estacionario, pero depende del futuro). (d) $1-0{,}2z-0{,}48z^2=(1-0{,}8z)(1+0{,}6z)$, con raíces $1{,}25$ y $-1{,}667$: causal.

**Ejercicio 5.2** ★☆☆. Calcula los pesos $\psi_0,\dots,\psi_4$ y $\pi_0,\dots,\pi_3$ del ARMA(1,1) con $\phi=0{,}5$ y $\theta=0{,}3$.

**Pista.** $\psi_j=(\phi+\theta)\phi^{j-1}$ y $\pi_j=-(\phi+\theta)(-\theta)^{j-1}$ para $j\ge1$.

**Solución.** $\phi+\theta=0{,}8$. Los $\psi$ son $1$; $0{,}8$; $0{,}4$; $0{,}2$; $0{,}1$. Los $\pi$ son $1$; $-0{,}8$; $0{,}24$; $-0{,}072$.

**Ejercicio 5.3** ★★☆. Para el ARMA(1,1) con $\phi=0{,}5$, $\theta=0{,}3$ y $\sigma^2=1$, calcula $\gamma(0)$, $\gamma(1)$, $\gamma(2)$ y $\rho(1)$ con las ecuaciones de autocovarianza y comprueba $\gamma(0)=\sum\psi_j^2$ con los $\psi$ del ejercicio anterior.

**Pista.** Usa [(5.11)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-arma11). Para comprobar, suma $\psi_0^2+\cdots+\psi_4^2$ y agrega la cola geométrica $\psi_4^2/(1-\phi^2)\cdot\phi^2$.

**Solución.** $\gamma(0)=(1+0{,}3+0{,}09)/0{,}75=1{,}8533$; $\gamma(1)=0{,}8\cdot1{,}15/0{,}75=1{,}2267$; $\gamma(2)=0{,}5\cdot1{,}2267=0{,}6133$; $\rho(1)=0{,}6619$. Por los pesos: $1+0{,}64+0{,}16+0{,}04+0{,}01=1{,}85$ y la cola $\psi_5^2+\cdots=0{,}0025/0{,}75=0{,}0033$, en total $1{,}8533$.

**Ejercicio 5.4** ★★☆. Para un ARMA(1,1) sin raíces comunes y con $\phi\ne0$, $\theta\ne0$: ¿cuándo existe una solución estacionaria causal y cuándo es invertible? Demuéstralo con las raíces. ¿Qué pasa con $\theta=-\phi$?

**Pista.** Las raíces son $1/\phi$ y $-1/\theta$. Con $\theta=-\phi$ revisa si se cumple la hipótesis de no tener raíces comunes.

**Solución.** Hay solución causal si y solo si $\phi(z)\ne0$ en $|z|\le1$ (teorema de la sección 2): la raíz de $\phi(z)=1-\phi z$ es $1/\phi$, fuera del círculo si y solo si $|\phi|<1$. Es invertible si y solo si $\theta(z)=1+\theta z$, cuya raíz es $-1/\theta$, no se anula en $|z|\le1$, es decir, si $|\theta|<1$. Con $\theta=-\phi$ las dos raíces coinciden en $1/\phi$: los polinomios tienen un factor común, no se cumple la hipótesis del teorema y el modelo se reduce a $X_t=Z_t$ (si $|\phi|<1$).

**Ejercicio 5.5** ★★☆. Demuestra que $\rho(1)=0$ en el ARMA(1,1) con $\theta=-\phi$ y calcula $\rho(1)$ con $\phi=0{,}7$ y $\theta=-0{,}6$. ¿Se distingue de cero con $n=200$?

**Pista.** Usa [(5.9)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-rho1) y la banda $1{,}96/\sqrt{n}$.

**Solución.** El numerador de [(5.9)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-rho1) contiene $\phi+\theta=0$. Con $\theta=-0{,}6$: $(0{,}1)(1-0{,}42)/(1-0{,}84+0{,}36)=0{,}058/0{,}52=0{,}1115$, menor que la banda $0{,}1386$: con 200 datos ese valor teórico no se distingue de cero, y el modelo se confunde con un ruido blanco.

**Ejercicio 5.6** ★★★. Sea $X_t$ un AR(1) con $|\phi|>1$, $X_t=\phi X_{t-1}+Z_t$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Calcula su función generadora $G(z)$ y demuestra que coincide con la de un AR(1) causal con coeficiente $1/\phi$ y varianza $\sigma^2/\phi^2$.

**Pista.** Usa $G(z)=\sigma^2/[\phi(z)\phi(z^{-1})]$ con $\phi(z)=1-\phi z$ y aplica [(5.17)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-reflexion) al factor del denominador.

**Solución.** $G(z)=\sigma^2/[(1-\phi z)(1-\phi/z)]$. Con $\phi'=1/\phi$: $1-\phi z=-\phi z\,(1-\phi'/z)$ y $1-\phi/z=-(\phi/z)(1-\phi'z)$, cuyo producto es $\phi^2(1-\phi'z)(1-\phi'/z)$. Entonces $G(z)=(\sigma^2/\phi^2)/[(1-\phi'z)(1-\phi'/z)]$, la generadora de un AR(1) con coeficiente $\phi'=1/\phi$ (causal, porque $|\phi'|<1$) y varianza $\sigma^2/\phi^2$.

**Ejercicio 5.7** ★★★. Demuestra que la autocorrelación parcial de un MA(1) en el retardo 2 es $\phi_{22}=-\theta^2/(1+\theta^2+\theta^4)$ y evalúala con $\theta=0{,}5$.

**Pista.** Usa [(5.12)](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html#eq:st05-pac22) con $\rho(2)=0$ y $\rho(1)=\theta/(1+\theta^2)$.

**Solución.** $\phi_{22}=-\rho(1)^2/(1-\rho(1)^2)$. Con $\rho(1)^2=\theta^2/(1+\theta^2)^2$, el denominador es $\bigl((1+\theta^2)^2-\theta^2\bigr)/(1+\theta^2)^2=(1+\theta^2+\theta^4)/(1+\theta^2)^2$, y el cociente queda $-\theta^2/(1+\theta^2+\theta^4)$. Con $\theta=0{,}5$: $-0{,}25/1{,}3125=-0{,}1905$, el valor de la tabla.

**Ejercicio 5.8** ★★☆. Con `np.random.default_rng(2026)` simula 500 valores del ARMA(1,1) con $\phi=0{,}7$ y $\theta=0{,}4$ usando `ArmaProcess(...).generate_sample(500, distrvs=rng.standard_normal, burnin=500)`. Compara las autocorrelaciones muestrales $r_1,\dots,r_5$ y las parciales $\hat\phi_{11},\hat\phi_{22},\hat\phi_{33}$ con las teóricas.

**Pista.** Con `statsmodels.tsa.stattools`, `acf(x, nlags=5)` y `pacf(x, nlags=3)`. Las teóricas están en el texto.

**Solución.** Salen $r_1,\dots,r_5=0{,}825$; $0{,}584$; $0{,}415$; $0{,}311$; $0{,}255$, contra las teóricas $0{,}819$; $0{,}573$; $0{,}401$; $0{,}281$; $0{,}197$. Las parciales muestrales son $0{,}826$; $-0{,}304$; $0{,}128$, contra $0{,}819$; $-0{,}294$; $0{,}116$. La semejanza es buena en los primeros retardos; el retardo 5 se aparta ($0{,}255$ contra $0{,}197$) porque la autocorrelación muestral de un proceso con memoria larga tiene sesgo y mucha varianza en los retardos grandes.

## Con la IA

### Prompt para la IA: Revisa las raíces de mi ARMA

```
Te paso los coeficientes de un modelo ARMA(p, q) en la convención φ(B)X_t = θ(B)Z_t con φ(z) = 1 − φ₁z − … y θ(z) = 1 + θ₁z + …. Calcula las raíces de los dos polinomios y dime, en orden: si el modelo es causal y si es invertible; si los polinomios tienen una raíz común o casi común (y en ese caso qué modelo más pequeño equivale); qué raíz está más cerca del círculo unitario y cuánto tardan los pesos ψ en bajar al 1 %; y, si falla alguna condición, cuál es el modelo causal e invertible con la misma autocovarianza (raíces reflejadas y σ² corregida). Muéstrame el cálculo, no solo el veredicto.
```

## La idea clave

Un ARMA(p, q) es una receta $\phi(B)X_t=\theta(B)Z_t$, y que tenga sentido se lee en las raíces de dos polinomios. Es **causal** si las raíces de $\phi$ están fuera del círculo unitario (entonces $X_t=\sum\psi_jZ_{t-j}$ con $\psi=\theta/\phi$ y $|\psi_j|\le Ks^{-j}$, de modo que la raíz más cercana al círculo manda la memoria), e **invertible** si lo están las de $\theta$ (entonces el choque es una combinación del pasado observado). Si los dos polinomios comparten una raíz, el modelo es más pequeño de lo que parece: el ARMA(1,1) con $\theta=-\phi$ es ruido blanco. La autocovarianza se calcula con las ecuaciones $\gamma(k)-\sum\phi_i\gamma(k-i)=\sigma^2\sum\theta_j\psi_{j-k}$, que desde $k=q+1$ se vuelven la recursión del AR, y la parcial por Durbin-Levinson: en el ARMA con $q\ge1$ ninguna de las dos se corta. Y la función generadora $G(z)=\sigma^2\theta(z)\theta(z^{-1})/[\phi(z)\phi(z^{-1})]$ muestra que reflejar una raíz de dentro hacia fuera, corrigiendo $\sigma^2$, no cambia la autocovarianza: dos MA(1) con $\theta$ y con $1/\theta$ son indistinguibles en los datos, y por eso siempre se trabaja con la representación causal e invertible.

*Un ARMA es causal e invertible si las raíces de sus dos polinomios están fuera del círculo unitario.*

## Pruébate

### Pruébate

- **¿Por qué se exige que $\phi$ y $\theta$ no tengan factores comunes en la definición de ARMA?**
  Respuesta: Porque un factor común se cancela: el modelo describe el mismo proceso que otro más pequeño, y los parámetros dejan de estar determinados (ARMA(1,1) con $\theta=-\phi$ es ruido blanco para cualquier $\phi$).
- **¿Qué dice la condición de causalidad y qué hace la raíz más cercana al círculo?**
  Respuesta: Que $\phi(z)\ne0$ para $|z|\le1$. Los pesos caen como $|z|^{-j}$ con $z$ la raíz de menor módulo: cuanto más cerca de 1, más larga la memoria.
- **¿Cómo se ve en una serie simulada que las raíces de un AR(2) son complejas?**
  Respuesta: La autocorrelación ondula, con periodo $2\pi/\omega$ donde $\omega$ es el argumento de la raíz, y la serie muestra ciclos amortiguados.
- **¿Por qué un MA(1) con $\theta=2$ y otro con $\theta=0{,}5$ no se pueden distinguir con datos?**
  Respuesta: Porque tienen la misma autocovarianza si se ajusta $\sigma^2$: $\gamma(0)=\sigma^2(1+\theta^2)$ y $\gamma(1)=\sigma^2\theta$ coinciden con $\sigma^2$ y $\theta$ o con $\sigma^2\theta^2$ y $1/\theta$.
- **¿Por qué la autocorrelación parcial de un ARMA con $q\ge1$ no se corta?**
  Respuesta: Porque un MA invertible es un AR de orden infinito: ningún predictor con un número finito de rezagos lo reproduce, y los coeficientes solo decaen.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo calcula `np.roots` las raíces de un polinomio y por qué puede fallar con raíces muy cercanas entre sí?
   Pista: busca «numpy roots companion matrix eigenvalues».
2. ¿Cómo se sabe si todas las raíces están fuera del círculo sin calcularlas?
   Pista: busca «Schur-Cohn test» o «Jury stability criterion».
3. ¿Cómo hacen los programas de estimación para mantener las raíces fuera del círculo mientras optimizan?
   Pista: busca «Monahan transformation partial autocorrelations ARMA».
4. ¿Qué pasa con un proceso cuya raíz está exactamente en el círculo unitario y cuya memoria no se apaga con rapidez geométrica, sino como una potencia?
   Pista: busca «ARFIMA long memory fractional differencing».
5. ¿Para qué se usa la factorización espectral fuera de las series de tiempo?
   Pista: busca «spectral factorization Wiener-Hopf».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · Hyndman y Athanasopoulos, el libro libre en línea; el repositorio tiene su fuente y el enlace a la versión web, con el capítulo de ARIMA no estacional y ejemplos en R
- [ArmaProcess](https://www.statsmodels.org/stable/generated/statsmodels.tsa.arima_process.ArmaProcess.html) · la clase de statsmodels de la práctica, con isstationary, isinvertible, arroots y arma2ma
- [arma_acovf](https://www.statsmodels.org/stable/generated/statsmodels.tsa.arima_process.arma_acovf.html) · la función que resuelve las ecuaciones de autocovarianza
- [numpy.roots](https://numpy.org/doc/stable/reference/generated/numpy.roots.html) · las raíces de un polinomio, con la advertencia sobre el orden de los coeficientes
- [Autoregressive–moving-average model](https://en.wikipedia.org/wiki/Autoregressive%E2%80%93moving-average_model) · definición, causalidad e invertibilidad, en inglés
- [Partial autocorrelation function](https://en.wikipedia.org/wiki/Partial_autocorrelation_function) · la parcial y su cálculo, en inglés
- [ARMAacf](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ARMAacf.html) · la autocorrelación teórica de un ARMA en R

---

# La representación espectral de un proceso estacionario

*Hasta aquí la dependencia de una serie se midió retardo a retardo, con la autocovarianza. Este capítulo la mide frecuencia a frecuencia: cuánta de la varianza viene de las oscilaciones lentas, cuánta de las rápidas. Con la demanda de electricidad el resultado salta a la vista: de la primera diferencia del logaritmo, el $47{,}4\,\%$ de la varianza vive en una sola frecuencia, la de $12$ meses, y el $31{,}7\,\%$ en la de $6$. Se demuestra el teorema de Herglotz (la autocovarianza y la densidad espectral son la misma información), se calcula la densidad de cualquier ARMA, se prueba que un filtro lineal multiplica el espectro por $|\Psi|^2$ (y por eso la media móvil 2×12 borra la estación) y se estudia el periodograma, el estimador natural que, aunque no tiene sesgo, no mejora por mucho que crezca la muestra, y por qué hay que suavizarlo.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta el [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html) todo se dijo en el **dominio del tiempo** (*time domain*): la autocovarianza $\gamma(h)$ responde «¿cuánto se parece la serie a sí misma $h$ meses después?». Este capítulo responde la misma pregunta en el **dominio de la frecuencia** (*frequency domain*): «¿cuánta de la varianza viene de oscilaciones lentas y cuánta de rápidas?». Son dos descripciones de una misma información, y pasar de una a la otra se hace con la transformada de Fourier, la herramienta del curso de [ecuaciones en derivadas parciales](https://aaramirez.github.io/mate-ecuaciones-en-derivadas-parciales/temario.html) que aquí se usa sin repasarla más allá de lo necesario.

Dos convenciones. La **frecuencia angular** $\lambda\in[-\pi,\pi]$ se mide en radianes por periodo (por mes) y la **frecuencia** $\nu=\lambda/2\pi\in[0,\tfrac12]$ en ciclos por mes; el **periodo** de una oscilación es $1/\nu=2\pi/\lambda$ meses. Una oscilación anual tiene $\nu=1/12$ y periodo 12; la más rápida que se ve en datos mensuales tiene $\nu=\tfrac12$ (periodo de 2 meses). Y la serie que sirve de ejemplo es la demanda de electricidad $y_t$ del curso, pero diferenciada: $\nabla\log y_t$, con $n=239$ valores, que ya no tiene tendencia (la tendencia concentraría casi todo en las frecuencias más bajas).

*Diagrama: **El análisis espectral de una serie.** A la izquierda, el camino de los datos: transformada de Fourier, periodograma, suavizado y lectura de picos. A la derecha, el camino de la teoría: un modelo ARMA (*autoregressive moving average*, autorregresivo de media móvil) tiene una densidad espectral que se calcula de sus polinomios, y la autocovarianza y la densidad son la misma información. El capítulo recorre las dos columnas y las une.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-1))

## Ondas con amplitud aleatoria: el modelo más simple

> **Imagínalo así.** Un ecualizador de un equipo de sonido reparte la energía de la música entre graves, medios y agudos. La música no cambia: se descompone en notas puras, y cada barra del ecualizador dice cuánta energía tiene esa nota. El espectro de una serie es ese ecualizador.

El proceso estacionario más sencillo que tiene una frecuencia propia es una suma de ondas puras cuyas amplitudes se sortean. Se llama **onda con amplitud aleatoria** (*random-amplitude wave*) a

$$
X_t=\sum_{j=1}^{k}\bigl(A_j\cos\omega_jt+B_j\sin\omega_jt\bigr),\qquad 0<\omega_1<\cdots<\omega_k<\pi,\tag{6.1}
$$

donde las $2k$ variables $A_1,B_1,\dots,A_k,B_k$ tienen media 0, no están correlacionadas entre sí y $\operatorname{Var}A_j=\operatorname{Var}B_j=\sigma_j^2$. La forma con fase es equivalente: $R\cos(\omega t+\Phi)=A\cos\omega t+B\sin\omega t$ con $A=R\cos\Phi$ y $B=-R\sin\Phi$. Si la amplitud $R$ es fija y la fase $\Phi$ es uniforme en $[0,2\pi)$, entonces $A$ y $B$ tienen media 0, varianza $R^2/2$ y covarianza 0, porque $E\cos^2\Phi=\tfrac12$ y $E\cos\Phi\sin\Phi=0$.

**Proposición 6.1** (autocovarianza de las ondas). El proceso [(6.1)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-ondas) es estacionario y su autocovarianza es

$$
\gamma(h)=\sum_{j=1}^{k}\sigma_j^2\cos(\omega_jh).\tag{6.2}
$$

En particular $\gamma(0)=\sum_j\sigma_j^2$: cada onda aporta a la varianza total su propia varianza $\sigma_j^2$.

**Demostración · [Proposición 6.1](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-ondas).** Todos los sumandos tienen media 0, luego $EX_t=0$. Al multiplicar $X_{t+h}X_t$ y tomar esperanza, todos los productos entre variables distintas de la lista $A_1,B_1,\dots$ se anulan (no están correlacionadas) y quedan solo los cuadrados:

$$
E[X_{t+h}X_t]=\sum_j\sigma_j^2\bigl[\cos\omega_j(t+h)\cos\omega_jt+\sin\omega_j(t+h)\sin\omega_jt\bigr]=\sum_j\sigma_j^2\cos(\omega_jh),
$$

por la identidad $\cos a\cos b+\sin a\sin b=\cos(a-b)$ con $a=\omega_j(t+h)$ y $b=\omega_jt$. No depende de $t$. $\blacksquare$

∎

**Con la demanda.** Una onda anual de amplitud $R=10$ (periodo 12 meses) y otra semestral de amplitud $R=5$ (periodo 6) con fases al azar aportan varianzas $R^2/2=50$ y $12{,}5$: $\gamma(0)=62{,}5$, y el ciclo anual explica el $80\,\%$. Sumadas, las dos ondas ya no parecen ondas, pero cada una sigue siendo una raya limpia en el espectro.

*Diagrama: **Dos ondas y su espectro de líneas.** A la izquierda, la onda anual, la semestral y su suma, con fases sorteadas con la semilla 2026. A la derecha, el espectro: una raya de altura $50$ en $\nu=1/12$ y otra de altura $12{,}5$ en $\nu=1/6$. La altura de cada raya es la varianza que aporta esa frecuencia.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-2))

> **Laboratorio interactivo: Ondas con amplitud aleatoria: suma 2, 5 o 20 cosenos con fases al azar y mira la serie junto a las rayas de su espectro**
>
> Eliges cuántas ondas se suman (2, 5 o 20) y cómo se reparte la varianza entre ellas. A la izquierda arriba, la serie de 120 meses; abajo, las rayas del espectro, una por onda, con altura $R^2/2$. Con «Juego» las rayas se esconden: apuesta primero cuántas ondas hay mirando solo la serie. ¿Con cuántas ondas deja de verse el ciclo a simple vista? ¿Qué pasa con la autocorrelación en el retardo 12 cuando las frecuencias ya no son múltiplos de $1/12$?
>
> Cada onda es R cos(2πνt + Φ) con la fase Φ sacada al azar (semilla 2026); la varianza que aporta es R²/2, la altura de su raya. Con 2 ondas la serie es casi periódica; con 20 parece ruido, pero el espectro sigue mostrando las 20 rayas. Con «Juego» las rayas se esconden: adivina cuántas ondas hay mirando solo la serie.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-lab-3

La fórmula [(6.2)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-gamma-ondas) se lee mejor en complejos, con $\cos\omega h=\tfrac12(e^{i\omega h}+e^{-i\omega h})$:

$$
\gamma(h)=\sum_{j=1}^{k}\frac{\sigma_j^2}{2}\bigl(e^{i\omega_jh}+e^{-i\omega_jh}\bigr)=\int e^{ih\lambda}\,dF(\lambda),
$$

donde $F$ es una función escalonada que sube $\sigma_j^2/2$ en cada $\pm\omega_j$. Esa integral es la forma general de la siguiente sección. Dos observaciones. La autocovarianza de las ondas **no tiende a 0** (es periódica): el proceso nunca olvida su pasado, y las leyes de grandes números del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) que piden $\gamma(h)\to0$ no se aplican. Y el modelo parece una rareza, pero no lo es: más adelante se verá que todo proceso estacionario es, en un sentido preciso, el límite de sumas como [(6.1)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-ondas) con cada vez más ondas.

## El teorema de Herglotz: la autocovarianza como transformada de una distribución espectral

> **Imagínalo así.** Una receta dice «dos huevos, una taza de harina» y un análisis de laboratorio dice «tantos gramos de proteína, tantos de almidón». Son dos descripciones del mismo pastel, y a partir de una se reconstruye la otra. La autocovarianza es la receta en el tiempo; la distribución espectral, el análisis por frecuencias.

Del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) se sabe que la autocovarianza $\gamma$ de un proceso estacionario es par y **definida no negativa**: $\sum_{s,t=1}^{n}a_s\bar a_t\gamma(s-t)\ge0$ para todo $n$ y todos los $a\in\mathbb C^n$. Herglotz dice que eso es todo lo que hace falta, y que además cada una es una mezcla de ondas.

**Teorema 6.2** (Herglotz). Una función $\gamma:\mathbb Z\to\mathbb C$ es definida no negativa si y solo si

$$
\gamma(h)=\int_{(-\pi,\pi]}e^{ih\lambda}\,dF(\lambda)\qquad(h\in\mathbb Z)\tag{6.3}
$$

para una función $F$ no decreciente, continua por la derecha, con $F(-\pi)=0$. Esa $F$ es única y se llama **distribución espectral** (*spectral distribution function*); $F(\pi)=\gamma(0)$. Si $F$ tiene derivada $f$, esta es la **densidad espectral** (*spectral density*) y $\gamma(h)=\int_{-\pi}^{\pi}e^{ih\lambda}f(\lambda)\,d\lambda$.

Ejemplo con las ondas: $F$ es escalonada, así que no hay densidad; los saltos son las rayas. Otro ejemplo: el ruido blanco $\mathrm{RB}(0,\sigma^2)$ tiene $\gamma(h)=0$ para $h\ne0$, y $f(\lambda)=\sigma^2/2\pi$ es **constante**: todas las frecuencias aportan lo mismo, como la luz blanca, de ahí el nombre.

**Demostración · [Teorema 6.2](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-teo-herglotz).** (⇐) Si $\gamma$ es de la forma [(6.3)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-herglotz),

$$
\sum_{s,t}a_s\bar a_t\gamma(s-t)=\int\Bigl(\sum_sa_se^{is\lambda}\Bigr)\overline{\Bigl(\sum_ta_te^{it\lambda}\Bigr)}\,dF(\lambda)=\int\Bigl|\sum_sa_se^{is\lambda}\Bigr|^2dF(\lambda)\ge0,
$$

porque $F$ no decrece. (⇒) En el caso general, la idea es esta: para cada $n$ se define $f_n(\lambda)=\frac{1}{2\pi n}\sum_{s,t=1}^{n}e^{-is\lambda}\gamma(s-t)e^{it\lambda}$, que es $\ge0$ por hipótesis (con $a_s=e^{-is\lambda}$), cumple $\int_{-\pi}^{\pi}e^{ih\lambda}f_n(\lambda)\,d\lambda=(1-|h|/n)\gamma(h)$ para $|h|<n$, y las distribuciones $F_n(\lambda)=\int_{-\pi}^\lambda f_n$ están acotadas por $\gamma(0)$; el teorema de selección de Helly extrae una subsucesión que converge a una $F$, y al pasar al límite se obtiene [(6.3)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-herglotz). La unicidad sale de la unicidad de los coeficientes de Fourier. Esa demostración general se da solo como idea; el caso con autocovarianza sumable, el que usa el resto del capítulo, se demuestra completo a continuación. $\blacksquare$

∎

**Proposición 6.3** (Herglotz con autocovarianza sumable). Sea $\gamma$ real, par y definida no negativa, con $\sum_{h\in\mathbb Z}|\gamma(h)|<\infty$. Entonces la función

$$
f(\lambda)=\frac1{2\pi}\sum_{h=-\infty}^{\infty}\gamma(h)e^{-ih\lambda}=\frac1{2\pi}\Bigl(\gamma(0)+2\sum_{h\ge1}\gamma(h)\cos h\lambda\Bigr)\tag{6.4}
$$

es continua, real, par y **no negativa**, y $\gamma(h)=\int_{-\pi}^{\pi}e^{ih\lambda}f(\lambda)\,d\lambda$ para todo $h$. En particular $\operatorname{Var}X_t=\gamma(0)=\int f$: el área bajo la densidad es la varianza.

**Demostración · [Proposición 6.3](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-sumable).** La serie converge uniformemente (criterio de Weierstrass con $|\gamma(h)|$), luego $f$ es continua; es real y par porque $\gamma$ es par y real. **Inversión:** como la serie converge uniformemente, se integra término a término y $\int_{-\pi}^{\pi}e^{ih\lambda}e^{-ik\lambda}d\lambda=2\pi\delta_{hk}$ deja $\int e^{ih\lambda}f(\lambda)\,d\lambda=\gamma(h)$. **Positividad:** con $a_s=e^{-is\lambda}$ en la definición de función definida no negativa,

$$
0\le f_n(\lambda)=\frac1{2\pi n}\sum_{s,t=1}^{n}e^{-is\lambda}\gamma(s-t)e^{it\lambda}=\frac1{2\pi}\sum_{|h|<n}\Bigl(1-\frac{|h|}{n}\Bigr)\gamma(h)e^{-ih\lambda},
$$

donde se agruparon los $n-|h|$ pares con $s-t=h$. Los sumandos de la derecha están dominados por $|\gamma(h)|$, que es sumable, y convergen a $\gamma(h)e^{-ih\lambda}$; por convergencia dominada $f_n(\lambda)\to f(\lambda)$, y un límite de números no negativos es no negativo. $\blacksquare$

∎

Las cuentas de este capítulo usan siempre este caso: la autocovarianza de un ARMA causal decae geométricamente (cap. [4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) y [5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html)), así que es sumable y la densidad existe. La misma proposición dice cómo pasar de un lado al otro: $f$ es la serie de Fourier de $\gamma$, y $\gamma(h)$ son los coeficientes de Fourier de $f$.

*Diagrama: **El par de Fourier.** Para un autorregresivo de orden 1, AR(1), con $\phi=0{,}8$ y $\sigma^2=1$: a la izquierda su autocovarianza $\gamma(h)=\phi^{|h|}/(1-\phi^2)$ (empieza en $2{,}78$ y decae), a la derecha su densidad espectral (máximo $3{,}98$ en 0, mínimo $0{,}05$ en $\pi$). La serie de Fourier de la primera da la segunda y los coeficientes de la segunda dan la primera; el área bajo la densidad es $\gamma(0)$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-3))

Para leer espectros: **$f$ no cambia de información, cambia de ordenamiento.** Un proceso con autocorrelación positiva y lenta (como la demanda en niveles) concentra su densidad en las frecuencias bajas; uno que alterna de signo, en las altas. Además, todo proceso estacionario tiene una **representación espectral** $X_t=\int e^{it\lambda}\,dZ(\lambda)$ con incrementos de $Z$ no correlacionados y $E|dZ|^2=dF$ (teorema de Cramér): se enuncia, no se demuestra aquí, y es la versión continua de la suma de ondas [(6.1)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-ondas).

## La densidad espectral y la del ARMA, demostrada

> **Imagínalo así.** La densidad espectral de un proceso es como la huella de una receta. Si se sabe qué polinomios mezclan el ruido blanco para dar el ARMA, la huella sale de evaluar esos polinomios en el círculo unidad: no hace falta calcular ninguna autocovarianza.

Un proceso lineal es $X_t=\sum_{j\ge0}\psi_jZ_{t-j}$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$ (cap. [4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html)). Se escribe $\Psi(z)=\sum_j\psi_jz^j$ y, sobre el círculo unidad, $\Psi(e^{-i\lambda})=\sum_j\psi_je^{-ij\lambda}$.

**Proposición 6.4** (densidad de un proceso lineal). Si $\sum_j|\psi_j|<\infty$, la autocovarianza es sumable y la densidad espectral de $X_t$ es

$$
f_X(\lambda)=\frac{\sigma^2}{2\pi}\,\bigl|\Psi(e^{-i\lambda})\bigr|^2.\tag{6.5}
$$

**Demostración · [Proposición 6.4](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-lineal).** Del cap. 4, $\gamma(h)=\sigma^2\sum_j\psi_j\psi_{j+|h|}$. Entonces $\sum_h|\gamma(h)|\le2\sigma^2\bigl(\sum_j|\psi_j|\bigr)^2<\infty$ y la proposición anterior da $f$ como en [(6.4)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-f). Como $\gamma(h)=\sigma^2\sum_{(j,k):\,k-j=h}\psi_j\psi_k$ (la suma recorre los pares $j,k\ge0$ con $k-j=h$), la convergencia absoluta permite reordenar:

$$
2\pi f_X(\lambda)=\sigma^2\sum_{j,k\ge0}\psi_j\psi_ke^{-i(k-j)\lambda}=\sigma^2\Bigl(\sum_k\psi_ke^{-ik\lambda}\Bigr)\Bigl(\sum_j\psi_je^{ij\lambda}\Bigr)=\sigma^2\Psi(e^{-i\lambda})\overline{\Psi(e^{-i\lambda})},
$$

porque los $\psi_j$ son reales. $\blacksquare$

∎

**Corolario 6.5** (densidad del ARMA). Si $\phi(B)X_t=\theta(B)Z_t$ es un ARMA causal ($\phi(z)\ne0$ para $|z|\le1$, cap. [5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html)), su densidad espectral es

$$
f(\lambda)=\frac{\sigma^2}{2\pi}\,\frac{|\theta(e^{-i\lambda})|^2}{|\phi(e^{-i\lambda})|^2}.\tag{6.6}
$$

**Demostración · [Corolario 6.5](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-cor-arma).** Por causalidad $X_t=\sum\psi_jZ_{t-j}$ con $\Psi(z)=\theta(z)/\phi(z)$, que es analítica en un disco de radio mayor que 1 (porque $\phi$ no tiene ceros en $|z|\le1$ y los ceros están separados del círculo). Por tanto $|\psi_j|\le C\rho^j$ con $\rho<1$ (cap. 5), $\sum|\psi_j|<\infty$ y se aplica [(6.5)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-lineal) con $\Psi(e^{-i\lambda})=\theta(e^{-i\lambda})/\phi(e^{-i\lambda})$. $\blacksquare$

∎

La densidad de un ARMA es una **función racional** de $e^{-i\lambda}$; los ceros de $\phi$ cerca del círculo levantan los picos. Con $\sigma^2=1$, a mano:

- **Ruido blanco**: $2\pi f=1$, plano.
- **MA(1)** (promedio móvil de orden 1), $X_t=Z_t+\theta Z_{t-1}$: $2\pi f=1+2\theta\cos\lambda+\theta^2$. Con $\theta=0{,}8$ vale $3{,}24$ en $\lambda=0$ y $0{,}04$ en $\lambda=\pi$.
- **AR(1)**, $X_t=\phi X_{t-1}+Z_t$: $2\pi f=1/(1-2\phi\cos\lambda+\phi^2)$. Con $\phi=0{,}8$ vale $25$ en 0 y $0{,}31$ en $\pi$ (cociente $81$); con $\phi=-0{,}8$ al revés.

*Diagrama: **Cuatro espectros.** AR(1) con $\phi=0{,}8$, AR(1) con $\phi=-0{,}8$, ruido blanco y MA(1) con $\theta=0{,}8$, en escala logarítmica y en unidades de $\sigma^2$. Un coeficiente positivo reparte la varianza hacia el largo plazo; uno negativo, hacia la alternancia mes a mes.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-4))

Para el autorregresivo de orden 2, AR(2), $\phi(z)=1-\phi_1z-\phi_2z^2$, [(6.6)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-arma) da $2\pi f=\sigma^2/D(\lambda)$ con

$$
D(\lambda)=|\phi(e^{-i\lambda})|^2=1+\phi_1^2+\phi_2^2-2\phi_1(1-\phi_2)\cos\lambda-2\phi_2\cos2\lambda.\tag{6.7}
$$

**Proposición 6.6** (el pico del AR(2)). Sea $c_0=\phi_1(\phi_2-1)/(4\phi_2)$. Si $\phi_2<0$ y $|c_0|<1$, la densidad del AR(2) tiene un máximo local en $\lambda_0=\arccos c_0$ (si $\phi_2>0$ y $|c_0|<1$, ahí hay un mínimo local).

**Demostración · [Proposición 6.6](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-pico).** La densidad es máxima donde $D$ es mínima. De [(6.7)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-D), $D'(\lambda)=2\phi_1(1-\phi_2)\sin\lambda+4\phi_2\sin2\lambda=2\sin\lambda\,[\phi_1(1-\phi_2)+4\phi_2\cos\lambda]$, que se anula en $\sin\lambda=0$ (los extremos del intervalo) o en $\cos\lambda=c_0$. En $\lambda_0$ el corchete se anula, así que $D''(\lambda_0)=2\sin\lambda_0\cdot(-4\phi_2\sin\lambda_0)=-8\phi_2\sin^2\lambda_0$, positiva si y solo si $\phi_2<0$: $D$ tiene un mínimo y $f$ un máximo. $\blacksquare$

∎

**Con el AR(2) de periodo 12.** Si $\phi=(1{,}5;\,-0{,}75)$, las raíces de $\phi(z)$ están a distancia $1/\sqrt{0{,}75}=1{,}155$ del origen con ángulo exacto de $30^\circ$: un ciclo de 12 meses. Pero $c_0=0{,}875$, $\lambda_0=0{,}5054$ y el pico del espectro está en $\nu=0{,}0804$, de periodo **12,43** meses, no 12: el pico es **cercano** al ángulo de la raíz, no igual, y la diferencia se achica cuando la raíz se acerca al círculo (con $\phi=(1{,}6454;\,-0{,}9025)$ el periodo del pico es $12{,}05$). La altura es $2\pi f=64$ contra $16$ en $\lambda=0$: cuatro veces. Y el área bajo $f$ es $\gamma(0)=8{,}62$.

*Diagrama: **Raíces y espectro.** A la izquierda, las raíces de $\phi(z)$ de los dos AR(2): las del primero a distancia $1{,}155$ del origen, las del segundo a $1{,}053$, casi sobre el círculo, las dos con ángulo de $30^\circ$. A la derecha, sus espectros: el pico del primero es ancho y vale $64$; el del segundo, estrecho y alto, vale $421$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-5))

> **Laboratorio interactivo: Mueve los coeficientes de un AR(2) y mira cómo el pico del espectro se corre a la frecuencia del ciclo**
>
> Dos deslizadores, $\phi_1$ y $\phi_2$, y el mismo ruido simulado (semilla 2026) para todos. Se ven a la vez la serie, la autocorrelación teórica y muestral, las raíces de $\phi(z)$ en el plano complejo con el círculo unidad y la densidad espectral con el periodograma de la serie. ¿Qué coeficientes dan un pico en 12 meses? ¿Qué pasa con la altura y el ancho del pico al acercar las raíces al círculo? ¿Y qué ocurre al salir del triángulo de estacionariedad?
>
> Mueve φ₁ y φ₂: el ruido es el mismo (semilla 2026), así que ves cambiar solo los coeficientes. Con raíces complejas, el espectro tiene un pico cuyo periodo se lee en el ángulo de las raíces; cuanto más cerca del círculo, más alto y fino. Fuera del triángulo de estacionariedad no hay proceso.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-lab-1

El espectro del cap. 7 (ARIMA, *autoregressive integrated moving average*, el ARMA con diferencias) se obtiene con la misma fórmula, pero la densidad se vuelve infinita en $\lambda=0$ (una raíz unitaria cae sobre el círculo): el espectro de una serie integrada no existe como densidad. Y un resultado recíproco, que se enuncia sin demostrar: toda densidad espectral continua se aproxima, tanto como se quiera, por la de un ARMA (Brockwell y Davis, cor. 4.4.2). Por eso los ARMA bastan para describir la dependencia lineal de un proceso estacionario.

## Filtros lineales en frecuencia: la función de transferencia

> **Imagínalo así.** Un filtro de agua deja pasar el agua pero retiene la arena. Un filtro lineal sobre una serie deja pasar unas frecuencias y atenúa otras, y deja pasar cada una **multiplicada por un factor** que depende solo de su frecuencia.

Un **filtro lineal** (*linear filter*) transforma $\{X_t\}$ en $Y_t=\sum_{j}\psi_jX_{t-j}$, con pesos fijos $\psi_j$ y $\sum|\psi_j|<\infty$. La **función de transferencia** (*transfer function*) es $\Psi(e^{-i\lambda})=\sum_j\psi_je^{-ij\lambda}$; su módulo $|\Psi|$ es la **ganancia** (*gain*) y su argumento, el desfase. Las medias móviles y las diferencias del [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html) son filtros: $\nabla$ tiene $\psi_0=1,\psi_1=-1$.

**Teorema 6.7** (espectro de un proceso filtrado). Sea $\{X_t\}$ estacionario con media 0 y densidad espectral $f_X$ y sea $Y_t=\sum_j\psi_jX_{t-j}$ con $\sum|\psi_j|<\infty$ (reales). Entonces $\{Y_t\}$ es estacionario y su densidad espectral es

$$
f_Y(\lambda)=\bigl|\Psi(e^{-i\lambda})\bigr|^2f_X(\lambda).\tag{6.8}
$$

**Demostración · [Teorema 6.7](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-teo-filtro).** La serie que define $Y_t$ converge absolutamente en media cuadrática (porque $E|X_t|\le\sqrt{\gamma_X(0)}$ y $\sum|\psi_j|<\infty$), de modo que $EY_t=0$ y se puede intercambiar esperanza y suma:

$$
\gamma_Y(h)=E[Y_{t+h}Y_t]=\sum_j\sum_k\psi_j\psi_k\,\gamma_X(h-j+k).
$$

Esto no depende de $t$: $Y$ es estacionario. Se sustituye $\gamma_X(m)=\int e^{im\lambda}f_X(\lambda)\,d\lambda$:

$$
\gamma_Y(h)=\int_{-\pi}^{\pi}e^{ih\lambda}\Bigl(\sum_j\psi_je^{-ij\lambda}\Bigr)\Bigl(\sum_k\psi_ke^{ik\lambda}\Bigr)f_X(\lambda)\,d\lambda=\int_{-\pi}^{\pi}e^{ih\lambda}\,|\Psi(e^{-i\lambda})|^2f_X(\lambda)\,d\lambda.
$$

El intercambio de la integral con la doble suma se justifica porque la suma de los valores absolutos está acotada por $(\sum|\psi_j|)^2\int f_X<\infty$. Por la unicidad de Herglotz, $|\Psi|^2f_X$ es la densidad de $Y$. $\blacksquare$

∎

La interpretación es una multiplicación **frecuencia por frecuencia**: el filtro no mezcla frecuencias. Para una oscilación determinística lo dice más claro: si $X_t=\cos(\lambda t)$ entonces $Y_t=\operatorname{Re}\bigl[e^{i\lambda t}\sum_j\psi_je^{-ij\lambda}\bigr]=|\Psi|\cos(\lambda t+\arg\Psi)$: sale la misma onda con amplitud multiplicada por $|\Psi|$ y desplazada en la fase. Los filtros simétricos (medias móviles centradas) tienen $\Psi$ real y no desplazan; los causales como $\nabla$ sí.

*Diagrama: **El filtro como caja negra.** Entra un AR(1) con $\phi=0{,}8$, cuyo espectro es enorme en el largo plazo. El filtro $\nabla=1-B$ tiene $|\Psi|^2=2-2\cos\lambda$, que vale 0 en la frecuencia cero y 4 en $\nu=\tfrac12$. El producto es el espectro de la salida: la masa del largo plazo desapareció.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-6))

**Cuatro filtros que ya se usaron.**

- **Diferencia** $\nabla$: $|\Psi|^2=|1-e^{-i\lambda}|^2=2-2\cos\lambda=4\sin^2(\lambda/2)$. Anula la frecuencia 0 (la tendencia) y amplifica las altas: por eso diferenciar convierte un ritmo lento en uno ruidoso.
- **Diferencia estacional** $\nabla_{12}$: $|\Psi|^2=2-2\cos12\lambda=4\sin^2(6\lambda)$, que se anula en $\lambda=2\pi k/12$, $k=0,\dots,6$: borra a la vez la tendencia y la estación de periodo 12 con todos sus armónicos. Es la versión en frecuencia de la demostración del cap. 2.
- **Media móvil de $m=2q+1$ términos**, con pesos $1/m$: la suma geométrica $\sum_{j=-q}^{q}e^{-ij\lambda}=\dfrac{e^{iq\lambda}(1-e^{-im\lambda})}{1-e^{-i\lambda}}=\dfrac{\sin(m\lambda/2)}{\sin(\lambda/2)}$ da $\Psi(\lambda)=\dfrac{\sin(m\lambda/2)}{m\sin(\lambda/2)}$, con $\Psi(0)=1$ (deja pasar el nivel y las tendencias lineales) y ceros en $\lambda=2\pi k/m$.
- **Media móvil 2×12**, con pesos $1/12$ en $|j|\le5$ y $1/24$ en $j=\pm6$:

$$
\Psi(\lambda)=\frac1{12}\Bigl[\frac{\sin(11\lambda/2)}{\sin(\lambda/2)}+\cos6\lambda\Bigr]=\frac{\cos(\lambda/2)\,\sin6\lambda}{12\sin(\lambda/2)},\tag{6.9}
$$

donde la segunda igualdad sale de $\cos6\lambda\sin(\lambda/2)=\tfrac12[\sin(13\lambda/2)-\sin(11\lambda/2)]$ y de $\cos(\lambda/2)\sin6\lambda=\tfrac12[\sin(13\lambda/2)+\sin(11\lambda/2)]$. Vale $1$ en 0 y se anula en $\lambda=k\pi/6$, es decir, en $\nu=1/12,2/12,\dots,6/12$: la estación fija desaparece y la tendencia pasa. Es la prueba, en frecuencia, de que la 2×12 elimina una estación de periodo 12.

*Diagrama: **La ganancia al cuadrado de cuatro filtros.** $\nabla$ (vale 0 en el origen y sube a 4), $\nabla_{12}$ (cero en todos los múltiplos de $1/12$), la media móvil 2×12 (vale 1 en 0 y se anula en los múltiplos de $1/12$) y la media móvil simple de 5 términos (ceros en $0{,}2$ y $0{,}4$).* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-7))

**Con la demanda.** Sobre la primera diferencia del logaritmo, la 2×12 reduce la ordenada de $\nu=0{,}0837$ en un factor $|\Psi|^2=0{,}000017$ y la de $0{,}167$ en uno de $0{,}000014$: la varianza de la salida es el $0{,}14\,\%$ de la de entrada. Casi todo lo que había en esa serie era estación.

> **Laboratorio interactivo: Un filtro en frecuencia: aplica una media móvil de 12 meses y mira cómo su función de transferencia anula la frecuencia anual**
>
> Eliges la serie (la demanda en GWh o su primera diferencia del log), el filtro (media móvil de $m$ meses, $\nabla$ o $\nabla_{12}$) y el ancho $m$. Se ven la serie y su versión filtrada, la ganancia $|\Psi|^2$ con los ceros marcados y los periodogramas de entrada y salida junto al producto que predice el teorema. ¿Qué anchos $m$ anulan el año? ¿Por qué una media móvil de 5 términos no? ¿Qué le hace $\nabla$ a la estación?
>
> Un filtro Y(t) = Σ ψ(j) X(t − j) multiplica el espectro por |Ψ|² frecuencia por frecuencia. Con la media móvil de 12 meses (en rigor, la 2×12 centrada, con pesos 1/12 y medios en los extremos) la ganancia se anula en 1/12, 2/12, … : la estación desaparece y la tendencia pasa. Mueve m y mira dónde caen los ceros: en 1/m, 2/m, … (con m impar, media móvil simple de m términos). La curva punteada predice el periodograma de la salida.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-lab-4

El teorema también da la densidad del ARMA por otro camino: aplicando [(6.8)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-filtro) a ambos lados de $\phi(B)X_t=\theta(B)Z_t$ se obtiene $|\phi(e^{-i\lambda})|^2f_X=|\theta(e^{-i\lambda})|^2\sigma^2/2\pi$, y [(6.6)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-arma) sale al dividir, lo cual exige que $\phi$ no tenga ceros sobre el círculo (ejercicio 9). Lo que se gana con este camino es que vale también cuando el modelo es no causal.

## El periodograma

> **Imagínalo así.** Un prisma separa la luz en colores. El periodograma es el prisma de la serie: se le pasan los datos y devuelve cuánta energía llega en cada frecuencia. Con un detalle: es un prisma de una sola toma, sin repetirla, y esa toma única tiene ruido.

Con datos $x_1,\dots,x_n$ solo hay $n$ frecuencias distinguibles, las **frecuencias de Fourier** (*Fourier frequencies*) $\lambda_j=2\pi j/n$ con $-n/2<j\le n/2$, es decir, $\nu_j=j/n$. La **transformada de Fourier discreta** es $d_j=n^{-1/2}\sum_{t=1}^{n}x_te^{-it\lambda_j}$ y el **periodograma** (*periodogram*) es

$$
I(\lambda_j)=|d_j|^2=\frac1n\Bigl|\sum_{t=1}^{n}x_te^{-it\lambda_j}\Bigr|^2.\tag{6.10}
$$

Para $j\ne0$ da lo mismo restar o no la media, porque $\sum_te^{-it\lambda_j}=0$. Se calcula con la FFT (*fast Fourier transform*), en $O(n\log n)$ operaciones. Aunque el periodograma se evalúa en cualquier $\lambda$ con la misma fórmula, en las frecuencias de Fourier conserva toda la información de la serie.

**Proposición 6.8** (el periodograma es la transformada de la autocovarianza muestral). Sea $\hat\gamma(h)=\frac1n\sum_{t=1}^{n-|h|}(x_{t+|h|}-\bar x)(x_t-\bar x)$ (divisor $n$, cap. [1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html)). Entonces, para todo $\lambda$ y con $x$ centrada,

$$
I(\lambda)=\sum_{|h|<n}\hat\gamma(h)e^{-ih\lambda},\qquad\hat\gamma(h)=\frac1{2\pi}\int_{-\pi}^{\pi}I(\lambda)e^{ih\lambda}\,d\lambda\quad(|h|<n),\tag{6.11}
$$

y en las frecuencias de Fourier $\frac1n\sum_{j}I(\lambda_j)=\hat\gamma(0)$ (la suma recorre las $n$ frecuencias): **la varianza muestral se reparte entre las frecuencias.**

**Demostración · [Proposición 6.8](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-pares).** Se desarrolla el módulo al cuadrado y se agrupan los pares $(s,t)$ con $s-t=h$: $I(\lambda)=\frac1n\sum_{s,t}x_sx_te^{-i(s-t)\lambda}=\sum_{|h|<n}\bigl(\frac1n\sum_{t}x_{t+|h|}x_t\bigr)e^{-ih\lambda}=\sum_h\hat\gamma(h)e^{-ih\lambda}$. Es un polinomio trigonométrico, y sus coeficientes se recuperan con la ortogonalidad $\frac1{2\pi}\int e^{i(h-k)\lambda}d\lambda=\delta_{hk}$, lo que da la segunda igualdad. Para la tercera, $\frac1n\sum_{j}e^{-ih\lambda_j}$ vale 1 si $h=0$ y 0 si $0<|h|<n$ (suma geométrica de raíces $n$-ésimas de la unidad), de modo que $\frac1n\sum_jI(\lambda_j)=\sum_h\hat\gamma(h)\cdot\frac1n\sum_je^{-ih\lambda_j}=\hat\gamma(0)$. $\blacksquare$

∎

Así el periodograma es **idéntico en información** a la autocovarianza muestral, su versión en frecuencia, y es el estimador natural: sustituir $\gamma$ por $\hat\gamma$ en [(6.4)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-f) da $I(\lambda)/2\pi$.

*Diagrama: **Dos caminos al mismo número.** El de los programas, la FFT seguida del módulo al cuadrado, y el de la teoría, la suma de $\hat\gamma(h)e^{-ih\lambda}$, dan el mismo $I(\lambda_j)$. Abajo, las dos consecuencias de [(6.11)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-pares): la varianza se reparte entre las frecuencias (Parseval) y $\hat\gamma$ se recupera de $I$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-8))

**Con la demanda.** El periodograma de $\nabla\log y_t$ ($n=239$) tiene su máximo en $j=20$, $\nu=20/239=0{,}0837$ ciclos por mes (periodo $11{,}95$ meses), con $I=0{,}0830$, y otro en $j=40$, $\nu=0{,}167$ (periodo $5{,}98$), con $I=0{,}0556$. Por Parseval, $2I(\lambda_j)/(n\hat\gamma(0))$ es la parte de la varianza que aporta esa frecuencia (con su gemela negativa): $47{,}4\,\%$ el año y $31{,}7\,\%$ el semestre, el $79{,}1\,\%$ entre las dos. El segundo es el segundo armónico de una estación con dos picos, verano e invierno (cap. 2). Las otras 117 frecuencias positivas se reparten el $21\,\%$.

*Diagrama: **El periodograma de la demanda.** Las ordenadas crudas de $\nabla\log y_t$ (gris) con los dos picos de $1/12$ y $1/6$, y dos versiones suavizadas: con $m=2$ (verde), que conserva los dos picos, y con $m=10$ (naranja), cuya ventana mide $0{,}088$ ciclos por mes y junta en una loma los dos picos, separados por $0{,}084$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-10))

> **Laboratorio interactivo: El periodograma de la demanda eléctrica: suavízalo con ventanas de distinto ancho y mira aparecer el pico de 12 meses**
>
> Primero ves la serie y apuestas el periodo de su ciclo más fuerte; después se revela el periodograma. Con el semiancho $m$ y la ventana (rectangular o triangular) se promedian $2m+1$ ordenadas vecinas y se calcula el intervalo del 95 %. Hay cuatro series: $\nabla\log$ de la demanda, el log sin diferenciar, la temperatura y un ruido blanco para contrastar. ¿Qué $m$ deja ver los dos picos sin ruido? ¿Con qué $m$ se juntan? ¿Qué hace el ruido blanco, y qué pasa si cambias de semilla?
>
> Primero mira la serie y apuesta cuál es el periodo, en meses, de su ciclo más fuerte; después revela el periodograma. Con m = 0 se ven las ordenadas crudas; al subir m se promedian 2m + 1 vecinas: la curva se calma y los picos se ensanchan. Aquí se usan los 240 meses (no se pronostica nada, así que 2024 no se reserva). La barrita «IC 95 %» muestra, en escala logarítmica, cuánto puede errar cada punto suavizado.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-lab-2

## Propiedades asintóticas del periodograma y por qué hay que suavizarlo

> **Imagínalo así.** Un termómetro que da la temperatura media de un solo segundo no se vuelve más preciso porque se alargue el día: cada segundo tiene su propio azar. Medir más tiempo da más segundos, no segundos mejores. Con el periodograma pasa igual: más datos dan **más frecuencias**, no una estimación mejor de cada una.

Qué tan bien estima $I(\lambda)$ a $2\pi f(\lambda)$ se responde en dos partes, el sesgo y la varianza.

**Teorema 6.9** (el periodograma es asintóticamente insesgado). Sea $X_t$ estacionario con $\sum|\gamma(h)|<\infty$, y sean $\lambda_{j(n)}\ne0$ frecuencias de Fourier con $\lambda_{j(n)}\to\lambda$. Entonces $E\,I(\lambda_{j(n)})\to2\pi f(\lambda)$.

**Demostración · [Teorema 6.9](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-teo-sesgo).** Como $\sum_te^{-it\lambda_j}=0$ para $j\ne0$, $I(\lambda_j)=\frac1n|\sum_t(X_t-\mu)e^{-it\lambda_j}|^2$ y, con la media $\mu$ ya restada, $E\,I(\lambda_j)=\frac1n\sum_{s,t}\gamma(s-t)e^{-i(s-t)\lambda_j}=\sum_{|h|<n}\bigl(1-\frac{|h|}n\bigr)\gamma(h)e^{-ih\lambda_j}$. Cada sumando converge a $\gamma(h)e^{-ih\lambda}$ y está dominado por $|\gamma(h)|$, que es sumable: por convergencia dominada el límite es $\sum_h\gamma(h)e^{-ih\lambda}=2\pi f(\lambda)$. $\blacksquare$

∎

El sesgo se va; la varianza no. El caso gaussiano de ruido blanco lo prueba completo.

**Proposición 6.10** (el periodograma del ruido blanco gaussiano). Si $Z_1,\dots,Z_n$ son independientes $N(0,\sigma^2)$, las ordenadas $I(\lambda_j)$ con $0<\lambda_j<\pi$ son **independientes** y cada una tiene la distribución de $\sigma^2\chi^2_2/2$, es decir, **exponencial** de media $\sigma^2=2\pi f$. En particular $\operatorname{Var}I(\lambda_j)=\sigma^4$ **no depende de $n$**.

**Demostración · [Proposición 6.10](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-expo).** Sean $A_j=\sqrt{2/n}\sum_tZ_t\cos t\lambda_j$ y $B_j=\sqrt{2/n}\sum_tZ_t\sin t\lambda_j$. Son combinaciones lineales de normales independientes: conjuntamente normales con media 0. Sus varianzas y covarianzas salen de la ortogonalidad de los cosenos y senos en las frecuencias de Fourier: para $0<j,k<n/2$, $\sum_{t=1}^n\cos t\lambda_j\cos t\lambda_k=\frac n2\delta_{jk}$, $\sum\sin t\lambda_j\sin t\lambda_k=\frac n2\delta_{jk}$ y $\sum\cos t\lambda_j\sin t\lambda_k=0$ (se reducen a $\sum_te^{it(\lambda_j\pm\lambda_k)}$, que vale 0 si $\lambda_j\pm\lambda_k\notin2\pi\mathbb Z$, por ser suma geométrica de raíces de la unidad). Luego $\operatorname{Var}A_j=\operatorname{Var}B_j=\sigma^2$ y todas las covarianzas son 0; normales no correlacionadas son independientes. Finalmente $I(\lambda_j)=\frac1n\bigl[(\sum Z_t\cos t\lambda_j)^2+(\sum Z_t\sin t\lambda_j)^2\bigr]=\frac12(A_j^2+B_j^2)$, y $(A_j^2+B_j^2)/\sigma^2\sim\chi^2_2$. Su media es $\sigma^2$ y su varianza $\sigma^4$, porque $\operatorname{Var}\chi^2_2=4$. $\blacksquare$

∎

Dos consecuencias. La probabilidad de que una ordenada de ruido blanco supere $3\cdot2\pi f$ es $e^{-3}=0{,}05$: **de cada 20 frecuencias, una parece un pico** aunque no haya nada. Y el periodograma **no es consistente**: con 10 veces más datos hay 10 veces más ordenadas, y cada una sigue siendo exponencial. Para procesos lineales en general vale lo mismo de forma asintótica: $I(\lambda_j)/2\pi f(\lambda_j)$ se comporta como una exponencial estándar, independiente de las de otras frecuencias (se enuncia; Brockwell y Davis, teorema 10.3.2).

*Diagrama: **El periodograma no converge.** Ruido blanco normal de varianza 1 con la semilla 2026: arriba $n=100$ y abajo $n=1\,000$. La dispersión de las ordenadas alrededor del nivel verdadero (1) es la misma. A la derecha, la causa: cada ordenada es exponencial, y $P(I>3)=e^{-3}=0{,}05$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#06-diagrama-9))

**La salida: suavizar.** Como las ordenadas cercanas estiman casi lo mismo ($f$ es continua) e independientes entre sí, se promedian: el **estimador suavizado** es $\hat f(\lambda_j)=\frac1{2\pi}\sum_{|k|\le m}w_kI(\lambda_{j+k})$, con pesos $w_k\ge0$ que suman 1. La varianza baja por el factor $\sum w_k^2$; el costo es **sesgo**, porque se promedia sobre una banda de ancho $(2m+1)/n$ ciclos por mes en la que $f$ no es exactamente constante. Es el compromiso sesgo-varianza de siempre. Con pesos iguales ($m$ y ventana de Daniell) o triangulares, $\mathrm{gl}=2/\sum w_k^2$ **grados de libertad equivalentes** (*equivalent degrees of freedom*, gl) y, aproximadamente, $\mathrm{gl}\,\hat f/f\sim\chi^2_{\mathrm{gl}}$, de donde sale el intervalo del 95 %:

$$
\Bigl[\frac{\mathrm{gl}}{\chi^2_{\mathrm{gl},0{,}975}}\,\hat f,\ \frac{\mathrm{gl}}{\chi^2_{\mathrm{gl},0{,}025}}\,\hat f\Bigr].\tag{6.12}
$$

Para una sola ordenada ($\mathrm{gl}=2$) el factor va de $0{,}271$ a $39{,}5$: un cociente de **146** entre el extremo alto y el bajo. Con $m=2$ ($\mathrm{gl}=10$), de $0{,}488$ a $3{,}08$ (cociente $6{,}3$); con $m=10$ ($\mathrm{gl}=42$), de $0{,}680$ a $1{,}62$ (cociente $2{,}4$).

**Con la demanda.** Con $m=2$ el máximo sigue en $j=20$ y también se ve el de $j=40$; pero la ordenada del año baja de $0{,}0830$ a $0{,}0168$: la estación determinística es casi una raya, y al promediar $2m+1=5$ ordenadas se diluye entre sus vecinas. Con $m=10$ la ventana ($0{,}088$ ciclos por mes) es más ancha que la distancia entre los dos picos ($0{,}084$) y se funden: el máximo suavizado cae en $j=30$, que no es ninguna frecuencia estacional. **Ni demasiado poco ni demasiado:** sin suavizar, el intervalo no sirve de nada; con demasiado, se funden los rasgos que se buscan.

Otro remedio con la misma idea es el **método de Welch**: promediar los periodogramas de tramos solapados de la serie, cada uno con una ventana de datos (`scipy.signal.welch`; en R, `spec.pgram` y `spectrum`).

### Práctica (en la terminal): Calcula el periodograma con `scipy.signal.periodogram` y una estimación suavizada con `scipy.signal.welch` sobre un AR(2) simulado, y compáralos con la densidad teórica

Vas a simular el AR(2) con $\phi=(1{,}5;\,-0{,}75)$ con 240 y con 2 400 datos y a medir cuánto se parece cada estimación a la densidad del capítulo. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así (esta práctica simula sus datos y no baja ninguno):

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
```

Si ya la tienes, solo entra en la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

Guarda este programa como `espectro.py` en la carpeta.

```
"""Periodograma y método de Welch de un AR(2) simulado, frente a la densidad teórica.
Uso: python espectro.py   (en la carpeta series, con el entorno activado; escribe espectro.png)"""
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

rng = np.random.default_rng(2026)
phi1, phi2, sigma2 = 1.5, -0.75, 1.0
raiz = np.sqrt(-phi2)
print("las raíces de phi(z) están a distancia 1/%.3f = %.3f del origen, con ángulo %.1f grados (periodo %.1f meses)" % (raiz, 1 / raiz, np.degrees(np.arccos(phi1 / (2 * raiz))), 360 / np.degrees(np.arccos(phi1 / (2 * raiz)))))

def simula(n):
    z = rng.normal(0, np.sqrt(sigma2), n + 500)            # 500 valores de arranque que se descartan
    return signal.lfilter([1], [1, -phi1, -phi2], z)[500:]

def teorica(nu):
    """Densidad de una cara en ciclos por mes: 2 * sigma^2 / |phi(e^{-i 2 pi nu})|^2 (es 2 * 2*pi*f)."""
    z = np.exp(-2j * np.pi * nu)
    return 2 * sigma2 / np.abs(1 - phi1 * z - phi2 * z ** 2) ** 2

nu_f = np.linspace(0.001, 0.499, 600)
nu0 = np.arccos(phi1 * (phi2 - 1) / (4 * phi2)) / (2 * np.pi)   # el pico de la densidad (sección 3)
print("pico teórico (fórmula del cap.) en %.4f ciclos por mes (periodo %.2f meses), valor %.2f; en 0: %.2f" % (nu0, 1 / nu0, teorica(nu0), teorica(0.0)))

fig, ejes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
for ax, n in zip(ejes, (240, 2400)):
    x = simula(n)
    f, P = signal.periodogram(x)                             # una cara, detrend constante
    fw, W = signal.welch(x, nperseg=120)                     # ventana de Hann, solapamiento del 50 %
    r = P[1:-1] / teorica(f[1:-1])                           # cociente periodograma / densidad
    rw = W[1:-1] / teorica(fw[1:-1])
    print("n = %4d  periodograma: media del cociente %.3f, desviación típica %.3f | Welch (nperseg 120): media %.3f, desviación típica %.3f" % (n, r.mean(), r.std(), rw.mean(), rw.std()))
    ax.semilogy(f, P, color="0.7", lw=0.8, label="periodograma")
    ax.semilogy(fw, W, color="tab:green", lw=2, label="Welch, 120 por tramo")
    ax.semilogy(nu_f, teorica(nu_f), color="k", lw=2, label="densidad teórica")
    ax.set_title("n = %d" % n)
    ax.set_xlabel("frecuencia (ciclos por mes)")
ejes[0].set_ylabel("densidad (escala logarítmica)")
ejes[0].legend()
plt.tight_layout()
plt.savefig("espectro.png", dpi=120)
plt.show()
```

```
python espectro.py
```

**Qué observar:** que el cociente periodograma sobre densidad tiene media cercana a 1 (sin sesgo) pero **desviación típica cercana a 1 también con $n=240$ ($1{,}117$) y con $n=2\,400$ ($1{,}023$)**: diez veces más datos no acercan el periodograma a la curva, como dice la sección anterior (una exponencial tiene desviación típica igual a su media). El método de Welch, en cambio, baja de $0{,}561$ a $0{,}152$ al crecer $n$ con los tramos de 120 fijos, porque promedia más tramos; y su media se mantiene en $1{,}01$. La fórmula del capítulo da el pico en $\nu=0{,}0804$ (periodo $12{,}43$ meses), con valor $128$ en esta escala de una cara (el doble de $64$, porque `scipy` suma las frecuencias negativas), contra $32$ en frecuencia cero. Un periodograma crudo sin suavizar parece lleno de picos falsos: son las exponenciales.

> **En la práctica.** **Dónde vive el análisis espectral.** `scipy.signal.periodogram` y `welch` calculan estimaciones de la densidad (con `scaling` y `return_onesided` para elegir la convención), `numpy.fft` da la transformada, y en R están `spec.pgram`, `spectrum` y `spec.ar` (que ajusta un AR y devuelve su espectro). En el **análisis de vibraciones** y en el **audio**, el espectro es la herramienta principal; en **telecomunicaciones**, un analizador de espectro muestra cuánta potencia hay en cada frecuencia de una señal, y los sistemas multiportadora como OFDM (*orthogonal frequency-division multiplexing*, multiplexación por división de frecuencias ortogonales; el de Wi-Fi y 4G/5G) se construyen sobre la misma transformada de Fourier. En la **desestacionalización oficial**, X-13ARIMA-SEATS del Census Bureau incluye gráficos de espectro para detectar estacionalidad residual en la serie ajustada, y en el **pronóstico de demanda eléctrica** los picos a 12 meses, 7 días y 24 horas confirman qué ciclos modelar. Precaución: los programas difieren en la constante (con $2\pi$ o sin ella, una cara o dos): comprueba la convención con un ruido blanco de varianza conocida.

## Ejercicios

**Ejercicio 6.1** ★☆☆. Sea $X_t=A\cos(\pi t/3)+B\sin(\pi t/3)$ con $A,B$ no correlacionadas, media 0 y varianza 4. Calcula $\gamma(h)$ para $h=0,\dots,6$ y su periodo. ¿Cuánto vale $f$ o qué hay en el espectro?

**Pista.** Aplica [(6.2)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-gamma-ondas) con $k=1$, $\omega=\pi/3$, $\sigma^2=4$.

**Solución.** $\gamma(h)=4\cos(\pi h/3)$: $4;\ 2;\ -2;\ -4;\ -2;\ 2;\ 4$ para $h=0,\dots,6$. Es periódica de periodo 6 y no tiende a 0. No hay densidad: el espectro es una sola raya de altura $\gamma(0)=4$ en $\nu=1/6$ (mitad de la varianza en $\lambda=\pi/3$ y mitad en $-\pi/3$).

**Ejercicio 6.2** ★☆☆. Un MA(1) $X_t=Z_t+0{,}5Z_{t-1}$ con $\sigma^2=1$. Calcula $2\pi f$ en $\lambda=0$ y en $\lambda=\pi$ y el cociente. ¿Hay más variación lenta o rápida?

**Pista.** Usa $2\pi f=1+2\theta\cos\lambda+\theta^2$, que también es $|1+\theta e^{-i\lambda}|^2$.

**Solución.** $2\pi f(0)=(1+0{,}5)^2=2{,}25$, $2\pi f(\pi)=(1-0{,}5)^2=0{,}25$, cociente $9$. Con $\theta>0$ hay más variación lenta (autocorrelación $\rho(1)=\theta/(1+\theta^2)=0{,}4>0$): la densidad es mayor en las frecuencias bajas.

**Ejercicio 6.3** ★★☆. Demuestra que si $\gamma$ es real y par, $f(\lambda)=\frac1{2\pi}\bigl(\gamma(0)+2\sum_{h\ge1}\gamma(h)\cos h\lambda\bigr)$ es real y par, y que $\int_{-\pi}^{\pi}f=\gamma(0)$. Con el AR(1) de $\phi=0{,}8$ y $\sigma^2=1$, comprueba que $f(0)=25/2\pi$ y que $\gamma(0)=1/(1-\phi^2)=2{,}78$ es el área bajo $f$ (dibuja o integra numéricamente).

**Pista.** Agrupa los términos $h$ y $-h$: $e^{-ih\lambda}+e^{ih\lambda}=2\cos h\lambda$. Integra término a término.

**Solución.** Por ser par, $\gamma(h)e^{-ih\lambda}+\gamma(-h)e^{ih\lambda}=2\gamma(h)\cos h\lambda$ y la suma es real y par en $\lambda$. Al integrar en $[-\pi,\pi]$, los cosenos con $h\ge1$ dan 0 y queda $\frac1{2\pi}\gamma(0)\cdot2\pi=\gamma(0)$. Para el AR(1), $2\pi f(0)=1/(1-\phi)^2=25$, luego $f(0)=25/2\pi=3{,}98$; el área bajo $f$ es $2{,}78=1/0{,}36$.

**Ejercicio 6.4** ★★☆. Para el AR(2) con $\phi=(1;\,-0{,}5)$ y $\sigma^2=1$, halla el periodo del ángulo de las raíces de $\phi(z)$ y el del pico de la densidad. ¿Coinciden? Calcula el valor de $2\pi f$ en el pico y en 0.

**Pista.** El ángulo $\theta$ de la raíz cumple $\cos\theta=\phi_1/(2\sqrt{-\phi_2})$; el pico, $\cos\lambda_0=\phi_1(\phi_2-1)/(4\phi_2)$. Evalúa $D(\lambda)$ de [(6.7)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-D).

**Solución.** Raíces: $\cos\theta=1/(2\sqrt{0{,}5})=0{,}7071$, $\theta=\pi/4$, periodo $8$. Pico: $\cos\lambda_0=1\cdot(-1{,}5)/(-2)=0{,}75$, $\lambda_0=0{,}7227$, periodo $8{,}69$: no coinciden, el pico está a una frecuencia algo menor. En el pico, $D=2{,}25-2\cdot1{,}5\cdot0{,}75+\cos2\lambda_0=2{,}25-2{,}25+0{,}125=0{,}125$ y $2\pi f=8$; en 0, $D(0)=(1-1+0{,}5)^2=0{,}25$ y $2\pi f=4$: el pico es el doble.

**Ejercicio 6.5** ★★☆. Sea $\{Z_t\}$ ruido blanco $(0,\sigma^2)$ y $Y_t=Z_t-Z_{t-1}$. Halla $f_Y$ con el teorema de filtros y compruébalo calculando $\gamma_Y$ y aplicando [(6.4)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-f). ¿Cuánto vale $\int f_Y$?

**Pista.** El filtro es $\Psi(z)=1-z$. Para $\gamma_Y$: $\gamma_Y(0)=2\sigma^2$, $\gamma_Y(\pm1)=-\sigma^2$.

**Solución.** $f_Y=\frac{\sigma^2}{2\pi}|1-e^{-i\lambda}|^2=\frac{\sigma^2}{2\pi}(2-2\cos\lambda)$. Por [(6.4)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-f): $\frac1{2\pi}(2\sigma^2+2(-\sigma^2)\cos\lambda)$, lo mismo. Su integral es $2\sigma^2=\gamma_Y(0)$. Es un MA(1) con $\theta=-1$, no invertible: su densidad vale 0 en $\lambda=0$, la marca de una raíz sobre el círculo.

**Ejercicio 6.6** ★★☆. Para la media móvil simple de 5 términos aplicada a ruido blanco de varianza $\sigma^2$, comprueba con [(6.8)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-filtro) que $\gamma_Y(0)=\sigma^2/5$ integrando $|\Psi|^2f$. Halla los periodos que anula.

**Pista.** $\int|\Psi|^2f\,d\lambda=\frac{\sigma^2}{2\pi}\int|\Psi|^2$. Usa la ortogonalidad de $e^{-ij\lambda}$ (Parseval para $\Psi$).

**Solución.** $\frac1{2\pi}\int|\Psi|^2\,d\lambda=\sum_j\psi_j^2=5\cdot\frac1{25}=\frac15$ (Parseval, por la ortogonalidad de las exponenciales), así que $\gamma_Y(0)=\sigma^2/5$, como la varianza de la media de 5 variables no correlacionadas. Los ceros están en $\lambda=2\pi k/5$, es decir $\nu=0{,}2$ y $0{,}4$: periodos de $5$ y $2{,}5$ meses. **No** anula el año ($\nu=1/12$ no es múltiplo de $1/5$).

**Ejercicio 6.7** ★★★. Con las hipótesis de [Proposición 6.10](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#st06-prop-expo), demuestra que el promedio $\bar I=\frac1{2m+1}\sum_{|k|\le m}I(\lambda_{j+k})$ de $2m+1$ ordenadas vecinas tiene varianza $\sigma^4/(2m+1)$ y que $2(2m+1)\bar I/\sigma^2\sim\chi^2_{2(2m+1)}$. ¿Qué dice esto del intervalo [(6.12)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-ic) y de la elección de $m$?

**Pista.** Cada $I(\lambda_{j+k})$ es $\sigma^2\chi^2_2/2$ e independiente de las demás. La suma de $\chi^2$ independientes es $\chi^2$ con los grados sumados.

**Solución.** La varianza de un promedio de $2m+1$ variables independientes de varianza $\sigma^4$ es $\sigma^4/(2m+1)$. Además $2(2m+1)\bar I/\sigma^2=\sum_k(2I_k/\sigma^2)$ es una suma de $2m+1$ variables $\chi^2_2$ independientes, o sea $\chi^2_{2(2m+1)}$. El intervalo [(6.12)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-ic) es exacto con $\mathrm{gl}=2(2m+1)$ si $f$ es constante en la banda; con $f$ variable aparece el sesgo. Elegir $m$ es elegir entre intervalos estrechos (m grande) y no mezclar picos distintos (m pequeño).

**Ejercicio 6.8** ★★★. Con `series.py` calcula el periodograma de la primera diferencia de $\log y_t$ de la demanda con `numpy.fft.fft`. Comprueba (a) que $I(\lambda_{20})\approx0{,}0830$ y que el $47{,}4\,\%$ de la varianza muestral está en $j=\pm20$; (b) la identidad de Parseval; (c) que el suavizado con $m=2$ da $0{,}0168$ en $j=20$.

**Pista**

`d = np.log(demanda()).diff().dropna().values`; `I = np.abs(np.fft.fft(d - d.mean()))**2 / len(d)`. Parseval: `I.sum()/len(d)` contra `d.var()`. Para (a), el factor es $2I_{20}/(n\hat\gamma(0))$.

**Solución.** Con $n=239$: `I[20]` $=0{,}08300$ y $2I_{20}/(239\cdot0{,}001465)=0{,}474$. (b) `I.sum()/239` y `d.var()` coinciden: $0{,}001465$. (c) `np.convolve` circular con cinco pesos de $1/5$ sobre `I` da $0{,}01678$ en $j=20$: la ordenada del año se divide casi por cinco, porque es una raya aislada.

**Ejercicio 6.9** ★★★. Aplica [(6.8)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-filtro) a ambos lados de $\phi(B)X_t=\theta(B)Z_t$ y deduce [(6.6)](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html#eq:st06-arma). ¿Qué hay que exigirle a $\phi$ para dividir y qué pasa si $\phi$ tiene una raíz sobre el círculo unidad?

**Pista.** $\phi(B)$ es un filtro finito con $\Psi(z)=\phi(z)$. $\theta(B)Z_t$ es un filtro de $Z_t$ con $\Psi(z)=\theta(z)$. La densidad de $Z$ es $\sigma^2/2\pi$.

**Solución.** El lado izquierdo es $\phi(B)X_t$, con densidad $|\phi(e^{-i\lambda})|^2f_X$; el derecho es $\theta(B)Z_t$, con $|\theta(e^{-i\lambda})|^2\sigma^2/2\pi$. Son el mismo proceso, luego las densidades coinciden y $f_X=\frac{\sigma^2}{2\pi}|\theta|^2/|\phi|^2$ **si $\phi(e^{-i\lambda})\ne0$**, es decir, si $\phi$ no se anula en el círculo. Con una raíz unitaria ($\phi(1)=0$, por ejemplo) no se puede dividir en ese $\lambda$: la ecuación solo dice $0\cdot f_X=\dots$ y no determina la densidad en ese punto (el proceso no es estacionario, cap. 7).

## Con la IA

### Prompt para la IA: Interpreta mi espectro

```
Te paso las ordenadas del periodograma de mi serie (frecuencias en ciclos por periodo e intensidades), el tamaño de la muestra y si la serie está diferenciada. Dime, en orden: qué frecuencias destacan y a qué periodos corresponden; si pueden ser un ciclo real o lo que el azar produce en un periodograma crudo (recuerda que cada ordenada es exponencial); con qué semiancho de ventana suavizarías y qué intervalo del 95 % queda; qué pasaría si la serie tuviera tendencia sin quitar; y qué filtro (diferencia o media móvil) quitaría cada pico que no me interesa.
```

## La idea clave

La autocovarianza y la densidad espectral son la misma información, una en el tiempo y otra en la frecuencia: Herglotz dice que toda autocovarianza es $\gamma(h)=\int e^{ih\lambda}dF$, y con autocovarianza sumable, $f(\lambda)=\frac1{2\pi}\sum\gamma(h)e^{-ih\lambda}$. Un filtro multiplica el espectro por $|\Psi|^2$ (la 2×12 anula $\nu=k/12$ y borra la estación) y la densidad de un ARMA es $\frac{\sigma^2}{2\pi}|\theta|^2/|\phi|^2$: los ceros de $\phi$ cerca del círculo levantan los picos. El periodograma, $|{\rm DFT}|^2/n$, es la autocovarianza muestral en frecuencia: no tiene sesgo pero su varianza no baja con $n$ (cada ordenada es exponencial) y por eso se suaviza. Con la demanda, el $79\,\%$ de la varianza de $\nabla\log y_t$ está en las frecuencias de 12 y 6 meses.

*Autocovarianza y espectro son la misma información: una mide la dependencia en el tiempo, la otra en la frecuencia.*

## Pruébate

### Pruébate

- **¿Qué significa que $\gamma(h)=\int e^{ih\lambda}f(\lambda)\,d\lambda$ para $h=0$?**
  Respuesta: Que el área bajo la densidad espectral es la varianza del proceso: $\gamma(0)=\int f$.
- **¿Por qué el espectro de un MA(1) con $\theta>0$ es mayor en frecuencias bajas que en altas?**
  Respuesta: Porque $2\pi f=1+2\theta\cos\lambda+\theta^2$ es máxima en $\lambda=0$ ($(1+\theta)^2$) y mínima en $\pi$ ($(1-\theta)^2$); el proceso tiene autocorrelación positiva y es «lento».
- **¿Por qué el pico de un AR(2) no está exactamente en el ángulo de las raíces?**
  Respuesta: Porque el espectro es $\sigma^2/|\phi|^2$ y $|\phi(e^{-i\lambda})|^2$ combina los dos factores de las raíces conjugadas; el mínimo se corre un poco, y menos cuanto más cerca del círculo estén las raíces.
- **¿Qué le hace la media móvil 2×12 a la frecuencia $\nu=1/12$?**
  Respuesta: La anula: su ganancia $\cos(\lambda/2)\sin6\lambda/(12\sin(\lambda/2))$ vale 0 en $\lambda=\pi/6$.
- **¿Por qué el periodograma no mejora al crecer $n$?**
  Respuesta: Porque cada ordenada es (asintóticamente) exponencial con desviación típica igual a su media; más datos dan más ordenadas, no ordenadas menos variables.
- **¿Qué se pierde al suavizar con una ventana ancha?**
  Respuesta: Resolución: se promedian frecuencias distintas y los picos cercanos se funden (con $m=10$, los de 12 y 6 meses de la demanda).

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la fuga espectral (*spectral leakage*) y cómo la reducen las ventanas de datos como la de Hann?
   Pista: busca «spectral leakage window function Hann».
2. ¿Por qué la FFT calcula la transformada en $O(n\log n)$ operaciones y no en $n^2$?
   Pista: busca «Cooley Tukey FFT algorithm».
3. ¿Qué es el aliasing (solapamiento de frecuencias) y por qué una serie mensual no puede ver ciclos de menos de 2 meses?
   Pista: busca «aliasing Nyquist frequency sampling».
4. ¿Qué dice el teorema de Wiener-Khinchin y en qué se parece a Herglotz?
   Pista: busca «Wiener-Khinchin theorem power spectral density autocorrelation».
5. ¿Qué es la transformada wavelet y qué ve que el periodograma no ve cuando la estación cambia con el tiempo?
   Pista: busca «wavelet transform time frequency analysis».

## Para saber más

### Para saber más

- [scipy.signal.periodogram](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.periodogram.html) · el periodograma de la práctica, con las convenciones de escala
- [scipy.signal.welch](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html) · el método de Welch y sus parámetros
- [spec.pgram en R](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/spec.pgram.html) · periodograma suavizado con ventanas de Daniell en R
- [Spectral density](https://en.wikipedia.org/wiki/Spectral_density) · densidad espectral de potencia, en inglés
- [Periodogram](https://en.wikipedia.org/wiki/Periodogram) · definición, propiedades y usos, en inglés
- [Herglotz representation theorem](https://en.wikipedia.org/wiki/Herglotz_representation_theorem) · el teorema y su relación con las funciones definidas positivas, en inglés
- [Stoffer: material y paquete astsa](https://nickpoison.github.io/) · la página de Stoffer, coautor del libro de Shumway y Stoffer sobre análisis espectral y series de tiempo, con el paquete astsa de R, en inglés
- [X-13ARIMA-SEATS](https://www.census.gov/data/software/x13as.html) · el programa oficial de desestacionalización del Census Bureau

---

# Procesos integrados: ARIMA

*El logaritmo del índice de la bolsa tiene autocorrelación 0,993 en el retardo 1, y sus rendimientos (la primera diferencia) solo −0,057: una diferencia bastó para dejar un ruido blanco. Es un proceso **integrado**, y el paseo al azar, con varianza $t\sigma^2$, es el más simple. Este capítulo define el ARIMA(p, d, q) y sus tres formas (en diferencias, de *shocks* aleatorios e invertida), demuestra que sus pesos ψ no son sumables, deduce que el suavizamiento exponencial es el predictor óptimo de un IMA(1,1) (*integrated moving average*, promedio móvil integrado: un ARIMA(0, 1, 1)) con $\alpha=1-\theta$ (con el índice, $\alpha=0{,}943$), contrasta la tendencia determinística con la estocástica y muestra qué pasa al diferenciar de más: 200 datos de tendencia lineal más ruido dejan un MA(1) con $\theta=1$ y autocorrelación $-0{,}512$ en el retardo 1.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta el [cap. 6](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html) todo proceso fue estacionario: su media y su autocovarianza no cambian con $t$. La demanda de electricidad no lo es (crece cerca de un 3 % al año), pero la serie de sus *cambios* sí se parece más a una. Este capítulo formaliza esa idea. Se usan los operadores $B$ y $\nabla=1-B$ del [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html), los procesos autorregresivos (AR, *autoregressive*) y de promedios móviles (MA, *moving average*) del [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html), el ARMA (AR y MA juntos), la causalidad y los pesos $\psi$ del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html) y la proyección del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html).

> **Imagínalo así.** El saldo de una cuenta de ahorros es la suma de todos los movimientos que ha tenido. Los depósitos y retiros de cada mes pueden ser perfectamente estables (media cero, variación pareja), pero el saldo se va alejando de donde empezó y nada lo devuelve. **Integrar** es acumular movimientos; **diferenciar** es volver a mirar los movimientos. Un proceso integrado es un saldo cuyos movimientos son estacionarios.

## Raíces unitarias y el paseo al azar

El saldo más sencillo acumula movimientos que no tienen ninguna memoria. El paseo al azar (*random walk*) se estudia con sus trayectorias y su recurrencia en [Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/02-paseo-al-azar.html); aquí interesa lo que dice de la serie de tiempo.

**Definición 7.1** (paseo al azar). Sea $Z_t\sim\mathrm{RB}(0,\sigma^2)$, un ruido blanco (RB, *white noise*). El **paseo al azar** (*random walk*) es $X_t=X_{t-1}+Z_t$ para $t\ge1$, con $X_0=0$, es decir $X_t=\sum_{s=1}^tZ_s$. Con **deriva** (*drift*) $\delta$ es $X_t=X_{t-1}+\delta+Z_t=\delta t+\sum_{s=1}^tZ_s$.

**Proposición 7.2** (el paseo al azar no es estacionario). Para $s\le t$, $\operatorname{Cov}(X_s,X_t)=s\sigma^2$. En particular $\operatorname{Var}X_t=t\sigma^2$ y $\operatorname{Corr}(X_s,X_t)=\sqrt{s/t}$. Como la varianza depende de $t$, el proceso no es estacionario.

**Demostración · [Proposición 7.2](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-paseo-no-est).** Por bilinealidad, $\operatorname{Cov}(X_s,X_t)=\sum_{u=1}^s\sum_{v=1}^t\operatorname{Cov}(Z_u,Z_v)$. Como el ruido blanco no tiene correlación, solo sobreviven los términos con $u=v$, que son $\sigma^2$ cada uno, y hay $\min(s,t)=s$ de ellos. Con $s=t$ sale $\operatorname{Var}X_t=t\sigma^2$, y la correlación es $s\sigma^2/\sqrt{s\sigma^2\cdot t\sigma^2}=\sqrt{s/t}$. $\blacksquare$

∎

*Diagrama: **Un paseo al azar no vuelve a ningún sitio.** Veinte trayectorias del paseo $X_t=\sum Z_s$ con $\sigma=1$ y 200 pasos (semilla 2026), una resaltada, dentro de la banda $\pm1{,}96\sqrt t$ que se abre sin parar. A la derecha, para comparar, un AR(1) con $\phi=0{,}5$: sus trayectorias oscilan en una banda de ancho fijo.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-1))

Hay dos consecuencias. La varianza no tiene un valor al que volver: tras $t=200$ pasos, un paseo con $\sigma=1$ se ha movido típicamente $\sqrt{200}\approx14$ unidades. Y la correlación entre dos instantes, $\sqrt{t/(t+h)}$, no depende solo del retardo $h$ sino también de $t$, y para $h$ pequeño es casi 1. Por eso la autocorrelación muestral de un paseo no estima nada y se ve como un decaimiento lentísimo.

Un paseo al azar es un AR(1) con $\phi=1$. El polinomio autorregresivo es $\phi(z)=1-z$ y se anula en $z=1$.

**Definición 7.3** (raíz unitaria). Un polinomio autorregresivo $\phi(z)$ tiene una **raíz unitaria** (*unit root*) si $\phi(1)=0$, es decir, si $(1-B)$ lo divide. Si $\phi(z)=(1-z)^d\,\phi_0(z)$ con $\phi_0$ sin raíces en $|z|\le1$, la raíz $z=1$ tiene multiplicidad $d$.

El [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) mostró que con $|\phi|=1$ la ecuación $X_t=\phi X_{t-1}+Z_t$ no tiene ninguna solución estacionaria. Qué tan cerca de la frontera se está lo mide la **semivida** (*half-life*) de un choque, $\ln0{,}5/\ln\phi$: $1{,}0$ periodos con $\phi=0{,}5$, $6{,}6$ con $0{,}9$, $69{,}0$ con $0{,}99$ e infinita con $1$. En una muestra de 200 datos, un AR(1) con $\phi=0{,}99$ y un paseo al azar apenas se distinguen a simple vista.

> **Laboratorio interactivo: Mueve φ hasta 1 en un AR(1): la serie deja de volver a su media y la autocorrelación muestral decae lentísimo**
>
> Un AR(1) con la misma sucesión de ruido (semilla 2026) y 200 datos. Mueves $\phi$ de 0 a 1,03 y ves la serie, la autocorrelación teórica $\phi^h$ junto a la muestral, y la raíz de $1-\phi z$ en el plano complejo, que se acerca al círculo unitario. Antes de revelar, apuesta cuánto vale la autocorrelación muestral en el retardo 20 con $\phi=0{,}99$. ¿Desde qué $\phi$ deja la serie de cruzar su media? ¿Qué pasa con la teórica cuando $\phi=1$, y con la muestral? ¿Y si $\phi>1$?
>
> La misma sucesión de ruido blanco Z_t (semilla 2026) alimenta todos los φ: solo cambia el coeficiente. Con φ = 1 la teórica no existe (no hay proceso estacionario) y la muestral sigue calculándose.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-lab-1

*Diagrama: **La autocorrelación de un AR(1) al acercarse a la raíz unitaria.** Cuatro paneles con la teórica $\phi^h$ (barras) y la muestral de 200 datos simulados con la semilla 2026 (puntos) para $\phi=0{,}5$, $0{,}9$, $0{,}99$ y $1$ (el paseo al azar, donde solo hay muestral). Con $\phi=0{,}5$ la autocorrelación muere en tres retardos; con $0{,}99$ la teórica vale $0{,}82$ a los 20, pero la muestral de estos 200 datos cae a $0{,}16$ (sesgo y varianza de la autocorrelación muestral cerca de la raíz unitaria); con $1$ decae casi en línea recta (muestral $0{,}33$ a los 20).* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-2))

*Diagrama: **La raíz de $1-\phi z$ se acerca al círculo unitario.** El plano complejo con el círculo $|z|=1$ y las raíces $z=1/\phi$ de cuatro AR(1): $2$ ($\phi=0{,}5$), $1{,}11$ ($0{,}9$), $1$ ($\phi=1$, sobre el círculo: raíz unitaria) y $0{,}91$ ($\phi=1{,}1$, dentro: explosivo). A la derecha, la trayectoria de cada uno.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-3))

El resultado se ve también con datos del curso. Con el logaritmo del índice de la bolsa (500 cierres), la autocorrelación muestral es $0{,}993$ en el retardo 1, $0{,}935$ en el 10 y $0{,}857$ en el 20 (en niveles, el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) dio $0{,}994$). En cambio, la de los rendimientos $\nabla\log x_t$ es $-0{,}057$ en el retardo 1, dentro de la banda $\pm0{,}088$ de $n=499$. Una diferencia basta: el índice es, en logaritmos, un paseo al azar. La desviación típica de un rendimiento es $0{,}0111$, y por eso un intervalo del 95 % para el logaritmo del índice a $h$ sesiones mide $\pm1{,}96\cdot0{,}0111\sqrt h$ y se abre con la raíz del horizonte.

Dos advertencias. Una prueba formal de si una serie tiene raíz unitaria (Dickey-Fuller) es del [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html). Y regresar un paseo al azar contra otro da correlaciones y $R^2$ altos sin relación real (la **regresión espuria**, *spurious regression*), un problema que se estudia en Econometría, todavía sin curso en esta biblioteca.

## El modelo ARIMA(p, d, q)

Si una raíz unitaria rompe la estacionariedad, diferenciar la quita: el paseo al azar $X_t$ tiene $\nabla X_t=Z_t$, que es ruido blanco. Se busca un modelo que generalice eso a cualquier ARMA.

**Definición 7.4** (ARIMA(p, d, q)). Sea $d\ge0$ entero. $\{X_t\}$ es un **ARIMA(p, d, q)** (*autoregressive integrated moving average*, ARMA integrado) si $Y_t=(1-B)^dX_t$ es un ARMA(p, q) causal, esto es,

$$
\phi(B)\,(1-B)^d\,X_t=\theta(B)\,Z_t,\qquad Z_t\sim\mathrm{RB}(0,\sigma^2),\tag{7.1}
$$

con $\phi(z)\ne0$ para $|z|\le1$ ($\theta$ se toma invertible salvo que se diga lo contrario). El polinomio autorregresivo completo, $\phi^*(z)=\phi(z)(1-z)^d$, tiene entonces $p$ raíces fuera del círculo unitario y una raíz unitaria de multiplicidad $d$.

Los casos de siempre son particulares: ARIMA(0, 0, 0) es ruido blanco, ARIMA(p, 0, q) es un ARMA y ARIMA(0, 1, 0) es el paseo al azar. ARIMA(1, 1, 0) es un proceso cuyos cambios siguen un AR(1), y ARIMA(0, 1, 1), también llamado IMA(1,1) (*integrated moving average*, promedio móvil integrado), es el de la sección 4. La ecuación [(7.1)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-arima) no determina $X_t$ por sí sola: hace falta dar los $d$ valores iniciales (que se toman sin correlación con $Z_t$, $t\ge1$), igual que una suma acumulada necesita su punto de partida. De ahí que el proceso, si $d\ge1$, **no sea estacionario**: la raíz unitaria impide una solución estacionaria (el criterio general de existencia es del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html)).

**Integrar.** Si $Y_t=\nabla^dX_t$ es el ARMA, $X_t$ se recupera sumando: con $d=1$, $X_t=X_0+\sum_{s=1}^tY_s$, y con $d=2$ se suma dos veces. Diferenciar y sumar son operaciones inversas, y de ahí el nombre: un ARIMA es un ARMA **integrado** (*integrated*).

*Diagrama: **De la serie al ARMA y de vuelta.** Arriba, un proceso integrado $X_t$ pasa por $\nabla^d$ a un ARMA(p, q) estacionario $Y_t$, donde se ajusta el modelo. Abajo, el camino del pronóstico: se pronostica $Y_t$ y la flecha «integrar» (sumar $d$ veces con los valores iniciales) lo devuelve a $X_t$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-4))

**La deriva.** Si en [(7.1)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-arima) se agrega una constante $c$ al lado derecho, $\nabla^dX_t$ tiene media $\mu=c/\phi(1)$ y la media de $X_t$ crece como un polinomio de grado $d$: con $d=1$ una recta de pendiente $\mu$ (el paseo con deriva), con $d=2$ una parábola. Con una sola diferencia, la deriva es una pendiente; con dos, una curvatura, y por eso rara vez se usa con $d\ge2$.

**Con las series del curso.** Los rendimientos del índice, $\nabla\log x_t$, tienen media $-0{,}00028$ y desviación $0{,}0111$: el logaritmo del índice es un ARIMA(0, 1, 0) con deriva despreciable. La demanda es otro caso: su logaritmo tiene autocorrelación $0{,}973$ en el retardo 1, pero la de $\nabla\log y_t$ sigue en $0{,}533$ en el retardo 1 y en $0{,}839$ en el 12: la primera diferencia no basta, porque queda la estación. De eso se ocupa el [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html).

> **Laboratorio interactivo: Diferencia una, dos y tres veces una serie y mira cuándo aparece un MA no invertible**
>
> Eliges un proceso (paseo al azar, tendencia lineal o cuadrática más ruido, IMA(1,1), AR(1)) y el número de diferencias $d$ de 0 a 3. Ves la serie original y la diferenciada, la autocorrelación teórica junto a la muestral, y las raíces del AR y del MA en el plano complejo, con las que caen sobre el círculo unitario en color de alerta. Apuesta antes qué autocorrelación en el retardo 1 tiene un paseo diferenciado dos veces. ¿Cuántas diferencias hacen falta para cada proceso? ¿Con cuál $d$ aparece la raíz $z=1$ en el MA? ¿Qué le pasa a la varianza al diferenciar de más?
>
> Las raíces son las de los polinomios del proceso diferenciado d veces. Cada diferencia de más agrega al MA un factor (1 − z), cuya raíz z = 1 cae justo en el círculo: ya no es invertible. Ruido blanco N(0, 1) con semilla 2026; 200 datos.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-lab-2

## Tres formas explícitas: en diferencias, de *shocks* aleatorios e invertida

Un ARIMA se puede escribir de tres maneras, cada una útil para una cosa. Sea $\psi(z)=\theta(z)/[\phi(z)(1-z)^d]$ y $\pi(z)=\phi(z)(1-z)^d/\theta(z)=1/\psi(z)$, desarrollados en serie de potencias alrededor de $0$.

1. **En diferencias**: $\phi(B)(1-B)^dX_t=\theta(B)Z_t$. Es la que se estima y se simula.
2. **De *shocks* aleatorios** (*random shock form*): $X_t=\sum_j\psi_jZ_{t-j}$. Dice cómo cada innovación pasada actúa sobre el presente.
3. **Invertida** (*inverted form*): $\sum_j\pi_jX_{t-j}=Z_t$, es decir $X_t=-\sum_{j\ge1}\pi_jX_{t-j}+Z_t$. Dice cómo el pasado de la serie predice su presente.

En un ARMA estacionario la segunda es una serie que converge en media cuadrática. Con una raíz unitaria cambia algo esencial. Para simplificar, el proceso arranca en $t=1$ con $X_0$ dado y $Z_s=0$ para $s\le0$. Con $d=1$ y $Y_t=\sum_{j\ge0}\chi_jZ_{t-j}$ el ARMA de las diferencias,

$$
X_t=X_0+\sum_{s=1}^tY_s=X_0+\sum_{m=1}^tZ_m\sum_{j=0}^{t-m}\chi_j=X_0+\sum_{k=0}^{t-1}\psi_kZ_{t-k},\qquad \psi_k=\sum_{j=0}^k\chi_j .\tag{7.2}
$$

Los $\psi_k$ de un ARIMA son las **sumas parciales** de los de su ARMA: un solo choque, sumado, deja huella. Y eso destruye la sumabilidad.

**Proposición 7.5** (los pesos ψ de un ARIMA no son sumables). Si $d\ge1$ y $\theta(1)\ne0$, entonces $\sum_j|\psi_j|=\infty$. Para $d=1$ además $\psi_j\to\theta(1)/\phi(1)\ne0$, así que tampoco $\sum\psi_j^2$ converge.

**Demostración · [Proposición 7.5](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-psi-no-sum).** Por la definición de $\psi$ vale, como identidad de series de potencias, $\phi(z)(1-z)^d\,\psi(z)=\theta(z)$. Supón que $\sum|\psi_j|<\infty$. Entonces la serie $\psi(z)$ converge absolutamente en $|z|\le1$ y es continua allí (criterio de Weierstrass), y la identidad vale para $|z|<1$. Haciendo $z\to1^-$ el lado izquierdo tiende a $\phi(1)\cdot0\cdot\psi(1)=0$ y el derecho a $\theta(1)\ne0$: contradicción. Para $d=1$, por [(7.2)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-psi), $\psi_k$ son las sumas parciales de los $\chi_j$, que son absolutamente sumables (el ARMA es causal), y tienden a $\sum\chi_j=\chi(1)=\theta(1)/\phi(1)$, distinto de cero. $\blacksquare$

∎

Con $\psi_j\to c\ne0$, la varianza que la forma de *shocks* da a $X_t$, $\sigma^2\sum_{k<t}\psi_k^2$, crece como $t\,c^2\sigma^2$: no es una serie convergente, y esa es otra manera de ver que el proceso no es estacionario.

La forma invertida sí tiene buen comportamiento si $\theta$ es invertible, y tiene una propiedad que explica los pronósticos.

**Proposición 7.6** (en un ARIMA invertible los pesos π suman cero). Si $d\ge1$ y $\theta(z)\ne0$ en $|z|\le1$, los $\pi_j$ decaen geométricamente y $\sum_j\pi_j=\pi(1)=0$. Por tanto $X_t=-\sum_{j\ge1}\pi_jX_{t-j}+Z_t$ con pesos $-\pi_j$ que **suman 1**: el pronóstico a un paso es una combinación del pasado de pesos unitarios.

**Demostración · [Proposición 7.6](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-pi-suman).** Como $\theta$ no tiene ceros en el disco cerrado, $1/\theta(z)$ es analítica allí y sus coeficientes decaen geométricamente; lo mismo $\pi(z)=\phi(z)(1-z)^d/\theta(z)$, que converge absolutamente en $|z|\le1$ y es continua. En $|z|<1$, $\pi(z)\theta(z)=\phi(z)(1-z)^d$; con $z\to1^-$, $\pi(1)\theta(1)=0$ y $\theta(1)\ne0$, luego $\pi(1)=0$. Como $\pi_0=1$, $\sum_{j\ge1}(-\pi_j)=1$. $\blacksquare$

∎

**Observación 7.7** (el signo de θ en este capítulo). Para el ARMA en general el curso escribe $\theta(z)=1+\theta_1z+\cdots$. Para el IMA(1,1) y en adelante (caps. 8 a 11, con el modelo de las líneas aéreas) se escribe el MA(1) como $1-\theta B$, es decir $\theta=-\theta_1$, con $\theta>0$ en los casos de interés. `statsmodels` y R reportan el coeficiente con el signo $1+\theta_1B$: el contrario.

El caso del IMA(1,1) $\nabla X_t=(1-\theta B)Z_t$ se calcula a mano. Aquí $\chi_0=1$, $\chi_1=-\theta$ y los demás son $0$: $\psi_0=1$ y $\psi_k=1-\theta$ para $k\ge1$ (constantes). Y

$$
\pi(z)=\frac{1-z}{1-\theta z}=1-(1-\theta)\sum_{j\ge1}\theta^{j-1}z^j,
$$

de modo que $X_t=(1-\theta)\sum_{j\ge1}\theta^{j-1}X_{t-j}+Z_t$. Los pesos del pasado son $(1-\theta),\ (1-\theta)\theta,\ (1-\theta)\theta^2,\dots$ y suman $1$ si $|\theta|<1$: un promedio ponderado con pesos que decaen geométricamente. Con $\theta=0{,}541$, el $\psi_j=0{,}459$ de todos los retardos y los pesos $\pi$ son $-0{,}459$; $-0{,}248$; $-0{,}134$; $-0{,}073$; $-0{,}039$, que son los de la parte regular del modelo final del curso (caps. 10 y 11, con el modelo de las líneas aéreas del [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html)).

*Diagrama: **Las tres formas de un ARIMA.** Tres cuadros enlazados por flechas para el ARIMA(0, 1, 1): en diferencias $\nabla X_t=(1-\theta B)Z_t$; de *shocks* $X_t=Z_t+(1-\theta)\sum_{j\ge1}Z_{t-j}$ (ψ constante: cada innovación deja un escalón); invertida $X_t=(1-\theta)\sum_{j\ge1}\theta^{j-1}X_{t-j}+Z_t$ (pesos π que decaen y suman 1). Entre ellas, las relaciones $\psi(z)=\theta(z)/[\phi(z)(1-z)^d]$ y $\pi(z)=1/\psi(z)$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-5))

*Diagrama: **Los pesos ψ, los pesos π y el promedio ponderado.** Izquierda: $\psi_j=0{,}459$ para $j\ge1$ (barras constantes, no sumables) y los pesos de la forma invertida $(1-\theta)\theta^{j-1}$ con $\theta=0{,}541$ (barras que decaen, suman 1). Derecha: los pesos $\alpha(1-\alpha)^j$ del suavizamiento exponencial para $\alpha=0{,}1$, $0{,}5$ y $0{,}9$, con semivida $6{,}6$; $1{,}0$ y $0{,}3$ periodos.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-6))

## Procesos de promedios móviles integrados y el suavizamiento exponencial

El IMA(1,1), un ARIMA(0, 1, 1), tiene una conexión notable con una receta de pronóstico que se usa desde los años cincuenta.

**Definición 7.8** (suavizamiento exponencial simple). Dada $\alpha\in(0,1]$, el **suavizamiento exponencial** (*exponential smoothing*) predice el valor siguiente con la recursión

$$
\hat X_{t+1}=\alpha X_t+(1-\alpha)\hat X_t .\tag{7.3}
$$

La predicción nueva es la anterior corregida con una fracción $\alpha$ del error que cometió. Desarrollada, $\hat X_{n+1}=\alpha\sum_{j=0}^{n-2}(1-\alpha)^jX_{n-j}+(1-\alpha)^{n-1}\hat X_2$: un **promedio ponderado** de todo el pasado con pesos que decaen en progresión geométrica y suman 1.

El parámetro $\alpha$ dice cuánto se confía en lo último: con $\alpha=1$ la predicción es el último dato; con $\alpha$ pequeño se promedia mucho pasado y la predicción apenas se mueve.

*Diagrama: **El suavizamiento exponencial, un paso a la vez.** El ciclo de cuatro pasos: predecir ($\hat X_{t}$ ya calculada), observar ($X_t$ llega), medir el error ($X_t-\hat X_t$) y corregir ($\hat X_{t+1}=\hat X_t+\alpha\,(X_t-\hat X_t)$); luego $t$ pasa a $t+1$ y se repite. Abajo, cinco pasos con $\alpha=0{,}5$ sobre los totales anuales de la demanda de 2005 a 2009 (43 832; 45 307; 45 988; 47 444 y 48 681 GWh), donde la predicción va siempre por detrás de una serie que sube.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-7))

**Teorema 7.9** (el suavizamiento exponencial es el predictor óptimo de un IMA(1,1)). Sea $X_t=X_{t-1}+Z_t-\theta Z_{t-1}$ para $t\ge1$, con $X_0=Z_0=0$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Entonces el mejor predictor lineal de $X_{n+1}$ dado $X_1,\dots,X_n$ obedece [(7.3)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-ses) con $\alpha=1-\theta$ y $\hat X_1=0$. Su error es $Z_{n+1}$, de varianza $\sigma^2$. Para $h\ge1$, $P_nX_{n+h}=P_nX_{n+1}$ (el pronóstico es plano) y el error de predicción a $h$ pasos tiene varianza $\sigma^2\bigl[1+(h-1)\alpha^2\bigr]$.

**Demostración · [Teorema 7.9](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-ses-optimo).** Sea $H_n=\operatorname{span}\{X_1,\dots,X_n\}$. De la recursión, cada $X_t$ es combinación de $Z_1,\dots,Z_t$; y al revés, $Z_t=\nabla X_t+\theta Z_{t-1}$ con $Z_1=X_1$ da, por inducción, que cada $Z_t\in H_t$. Luego $H_n=\operatorname{span}\{Z_1,\dots,Z_n\}$. Ahora $X_{n+1}=(X_n-\theta Z_n)+Z_{n+1}$. El primer sumando está en $H_n$ y $Z_{n+1}$ es ortogonal a $H_n$ (no tiene correlación con $Z_1,\dots,Z_n$ y tiene media cero). Por la caracterización de la proyección por ortogonalidad del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html), $P_nX_{n+1}=X_n-\theta Z_n$ y el error es $Z_{n+1}$. Lo mismo vale un paso antes, $P_{n-1}X_n=X_{n-1}-\theta Z_{n-1}$ (con $P_0X_1=0$), y por tanto $Z_n=X_n-P_{n-1}X_n$. Sustituyendo,

$$
P_nX_{n+1}=X_n-\theta\bigl(X_n-P_{n-1}X_n\bigr)=(1-\theta)X_n+\theta\,P_{n-1}X_n,
$$

que es [(7.3)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-ses) con $\alpha=1-\theta$. Para $h\ge2$, $X_{n+h}=X_{n+1}+\sum_{k=2}^h(Z_{n+k}-\theta Z_{n+k-1})$ y todos los $Z$ del segundo término son posteriores a $n$, luego ortogonales a $H_n$: $P_nX_{n+h}=P_nX_{n+1}$. El error es $X_{n+h}-P_nX_{n+1}=(1-\theta)\sum_{k=1}^{h-1}Z_{n+k}+Z_{n+h}$, con varianza $\sigma^2[(h-1)\alpha^2+1]$. $\blacksquare$

∎

Si en lugar de $\hat X_1=0$ se arranca con $\hat X_1=X_1$, como se hace con datos reales, la diferencia con el predictor óptimo es $(1-\alpha)^{t-1}X_1$, que se esfuma con $t$. Observa que los $\psi_j=\alpha$ del IMA(1,1) son lo que da la varianza $\sigma^2[1+(h-1)\alpha^2]$: el error crece con el horizonte, como en cualquier modelo integrado.

El rango práctico: $\alpha=1$ ($\theta=0$) es el paseo al azar, cuyo mejor predictor es el último dato; $\alpha\to0$ ($\theta\to1$) es una serie casi constante más ruido, y entonces el MA se acerca a la frontera de la invertibilidad, el tema de la sección 5. `statsmodels.tsa.holtwinters.SimpleExpSmoothing` y la familia ETS (*error, trend, seasonal*: error, tendencia y estación) de `forecast::ets` en R lo implementan; la misma receta es el **modelo de nivel local** (*local level model*) de **espacio de estados** (*state space*: una variable oculta, el nivel, que se actualiza en el tiempo y de la que solo se ve una versión con ruido), que se verá con el filtro de Kalman en el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html).

> **Laboratorio interactivo: El suavizamiento exponencial como IMA(1,1): mueve α y mira la predicción como un promedio ponderado del pasado y el θ que le corresponde**
>
> Eliges una serie (un IMA(1,1) simulado con $\theta=0{,}5$, el logaritmo del índice de la bolsa o la demanda mensual) y mueves $\alpha$. Ves la serie con su predicción a un paso, el pronóstico plano con sus bandas del 95 %, los pesos $\alpha(1-\alpha)^j$ del pasado y, tras pulsar «Revelar el mejor α», la suma de errores al cuadrado contra $\alpha$. Antes de revelar, apuesta el $\alpha$ óptimo para el logaritmo del índice. ¿Qué $\alpha$ recupera el $\theta=0{,}5$ del simulado? ¿Por qué el índice pide $\alpha$ cerca de 1 y qué falla en la demanda?
>
> El suavizamiento exponencial arranca con la primera predicción igual al primer dato y actualiza: predicción nueva = α · dato + (1 − α) · predicción anterior. El θ que le corresponde es θ = 1 − α en ∇X(t) = (1 − θB) Z(t). Las bandas usan el error típico σ · √(1 + (h − 1) α²), con σ el error a un paso.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-lab-3

Con los datos del curso. En el logaritmo del índice, el ajuste de máxima verosimilitud de un ARIMA(0, 1, 1) da $\hat\theta=0{,}057$, o sea $\alpha=0{,}943$: casi un paseo al azar. En el IMA simulado del laboratorio, con $\theta=0{,}5$, el mejor $\alpha$ de la muestra sale $0{,}47$ (y $0{,}549$ en el simulado con `numpy`, semilla 2026): hay error de muestreo, como siempre. Y en la demanda mensual el suavizamiento simple no sirve: tiene tendencia y estación, el mejor $\alpha$ es $1$ y los picos de julio y agosto se pierden. Habría que diferenciar también por estación ($\nabla_{12}$), tema de los caps. 8 y 9.

> **En la práctica.** **Dónde vive el suavizamiento exponencial.** Los operadores de redes y de sistemas eléctricos lo usan como pronóstico de base del tráfico o de la carga cuando la serie no tiene estación marcada, los almacenes para reponer inventario y los centros de contacto para estimar las llamadas de la próxima media hora. Sus extensiones con tendencia (Holt) y con estación (Holt-Winters) están en `statsmodels.tsa.holtwinters` y en `forecast::ets` de R.

## Tendencia determinística frente a tendencia estocástica

Una serie que crece puede hacerlo por dos razones muy distintas, y ver cuál es cambia el pronóstico.

**Definición 7.10** (tendencia determinística y estocástica). $\{X_t\}$ es **estacionaria en tendencia** (*trend-stationary*, tendencia determinística) si $X_t=a+bt+U_t$ con $\{U_t\}$ un ARMA causal de media cero. Es **estacionaria en diferencias** (*difference-stationary*, tendencia estocástica) si $\nabla X_t=\delta+Y_t$ con $\{Y_t\}$ un ARMA causal de media cero (el ARIMA con deriva, por ejemplo el paseo con deriva $\delta$).

En el primer caso la tendencia es una recta fija y la serie oscila alrededor. En el segundo la «tendencia» es la suma de todos los choques pasados más $\delta t$: la serie lleva su propio nivel.

**Proposición 7.11** (un choque se olvida o se arrastra). Se suma $\kappa$ a la innovación $Z_{t_0}$ de un proceso cuya forma de *shocks* es $X_t=\text{tendencia}+\sum_j\psi_jZ_{t-j}$. El efecto sobre $X_{t_0+h}$ es $\kappa\psi_h$. En una serie estacionaria en tendencia, $\psi_h\to0$ (geométricamente) y el choque se olvida. En una estacionaria en diferencias con $d=1$, $\psi_h\to\theta(1)/\phi(1)\ne0$: el choque deja un cambio permanente de nivel. Con el paseo al azar es exactamente $\kappa$ para todo $h\ge0$.

**Demostración · [Proposición 7.11](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-choque).** Todo es lineal en las innovaciones: sumar $\kappa$ a $Z_{t_0}$ suma $\kappa\psi_{t-t_0}$ a $X_t$ y deja los demás términos iguales. En una serie estacionaria en tendencia, $\psi_h$ son los pesos del ARMA causal $U_t$, que decaen geométricamente. En una estacionaria en diferencias, los $\psi_h$ son las sumas parciales de los del ARMA de las diferencias, y la proposición [Proposición 7.5](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-psi-no-sum) da su límite. $\blacksquare$

∎

También difieren los pronósticos. Si $\{U_t\}$ es estacionario, el error de predecir lejos tiene varianza acotada, $\gamma_U(0)$: la serie vuelve a la recta y la banda se estabiliza. En una serie con raíz unitaria, la varianza del error crece como $h\,\sigma^2c^2$ y la banda se abre con $\sqrt h$ sin límite. Elegir mal entre las dos subestima o sobreestima la incertidumbre del pronóstico.

*Diagrama: **El mismo choque en dos mundos.** Dos series con la misma sucesión de ruido y la misma pendiente $0{,}3$: con tendencia determinística ($\phi=0{,}5$, izquierda) y paseo con deriva (derecha), cada una con y sin un choque de $-5$ desviaciones en $t_0=70$. A la izquierda la serie con choque vuelve a la sin choque en unos 8 periodos (queda a menos de $0{,}02$); a la derecha queda $5$ por debajo para siempre. Abajo, la diferencia entre las dos versiones: $-5\cdot0{,}5^h$ contra $-5$ constante.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-8))

Hay otra manera de ver el contraste: ¿qué pasa si se diferencia una serie con tendencia determinística? Se obtiene un MA que parece estacionario y esconde un defecto.

**Proposición 7.12** (diferenciar una tendencia lineal da un MA(1) con θ = 1). Si $X_t=a+bt+Z_t$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$, entonces $\nabla X_t=b+Z_t-Z_{t-1}$: un MA(1) con media $b$ y $\theta=1$ en la convención $1-\theta B$. Su autocorrelación es $\rho(1)=-1/2$ y $\rho(h)=0$ para $h\ge2$. El proceso no es invertible: ni siquiera $Z_t$ se puede expresar como límite de combinaciones del pasado de $\nabla X$.

**Demostración · [Proposición 7.12](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-ma1-theta1).** $\nabla X_t=a+bt+Z_t-a-b(t-1)-Z_{t-1}=b+Z_t-Z_{t-1}$. Su autocovarianza: $\gamma(0)=2\sigma^2$, $\gamma(1)=\operatorname{Cov}(Z_t-Z_{t-1},Z_{t-1}-Z_{t-2})=-\sigma^2$ y $\gamma(h)=0$ para $h\ge2$, de donde $\rho(1)=-1/2$. Para la invertibilidad, el polinomio MA es $1-z$, con la raíz $z=1$ **sobre** el círculo unitario. Concretamente, sea $W_t=\nabla X_t-b=Z_t-Z_{t-1}$: la suma telescópica $\sum_{j=0}^mW_{t-j}=Z_t-Z_{t-m-1}$ no converge a $Z_t$ en media cuadrática, porque el error $Z_{t-m-1}$ tiene varianza $\sigma^2$ para todo $m$. $\blacksquare$

∎

En general, diferenciar $k+1$ veces un polinomio de grado $k$ más ruido blanco deja un MA de orden $k+1$ con polinomio $(1-z)^{k+1}$: el ruido blanco original queda atrapado dentro de las diferencias. La moraleja es que dos modelos distintos (tendencia más ruido, o paseo con deriva) dan en las diferencias medias parecidas pero estructuras de autocorrelación distintas: para el paseo, ruido blanco; para la tendencia, un MA(1) en $\theta=1$.

> **Laboratorio interactivo: Tendencia determinística o estocástica: genera las dos con la misma semilla, aplica un choque y mira cómo una lo olvida y la otra lo arrastra para siempre**
>
> Dos series con el mismo ruido: una recta más un AR(1) (que mueves con $\phi$) y un paseo con deriva. Eliges el tamaño y el momento del choque y ves cada serie con y sin choque, la diferencia entre las dos versiones y, si lo dejas marcado, el pronóstico a 40 periodos con su banda del 95 %. Antes de revelar, apuesta qué pasa 60 periodos después. ¿Cuánto tarda en olvidarse el choque con $\phi=0{,}9$? ¿Con $\phi=0$? ¿Por qué la banda del paseo se abre y la de la recta se queda quieta?
>
> Las dos series reciben la misma sucesión de ruido Z(t) (semilla 2026) y la misma pendiente 0,3. Con tendencia determinística: X(t) = 20 + 0,3t + U(t), con U(t) = φU(t−1) + Z(t). Paseo con deriva: X(t) = X(t−1) + 0,3 + Z(t). El choque se suma a Z(t₀). Las bandas son las de predecir 40 periodos desde el último dato: acotadas en la primera, crecientes como √h en la segunda.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-lab-4

Distinguir uno de otro con datos es difícil: con $n=200$ y $\phi$ cerca de 1, la serie con tendencia determinística y el paseo se parecen mucho (lo viste en el laboratorio 1). Las pruebas estadísticas son del [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html). En la demanda de electricidad el choque de abril a junio de 2020 duró tres meses y la serie volvió a su camino: es un choque **transitorio**, de los que se modelan como un atípico y no como una innovación (el [cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html) lo hace con tres variables de intervención). El modelo final del curso diferencia, y sin embargo ese choque no se arrastra.

## Sobrediferenciar: lo que pasa si se diferencia de más

Diferenciar de menos deja una raíz unitaria sin quitar (la autocorrelación decae lento, como en el laboratorio 1). Diferenciar de más es un error más sutil.

**Proposición 7.13** (una diferencia de más agrega una raíz unitaria al MA). Si $\{X_t\}$ es un ARMA(p, q) estacionario, $\phi(B)X_t=\theta(B)Z_t$, entonces $\nabla X_t$ es un ARMA(p, q+1) con polinomio de promedios móviles $(1-z)\theta(z)$. Tiene una raíz sobre el círculo unitario, y no es invertible.

**Demostración · [Proposición 7.13](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-sobredif).** Aplicando $(1-B)$ a ambos lados, $\phi(B)\,\nabla X_t=(1-B)\theta(B)Z_t$, y $(1-z)\theta(z)$ es un polinomio de grado $q+1$ que se anula en $z=1$. $\blacksquare$

∎

Si el proceso original ya era estacionario, la autocorrelación no se corrige: el MA agregado la estropea. El caso más limpio es el del ruido blanco.

**Proposición 7.14** (diferenciar ruido blanco k veces). Si $Z_t\sim\mathrm{RB}(0,\sigma^2)$, $\operatorname{Var}(\nabla^kZ_t)=\binom{2k}{k}\sigma^2$ y $\rho(1)=-k/(k+1)$. La varianza vale $\sigma^2$, $2\sigma^2$, $6\sigma^2$, $20\sigma^2$ y $70\sigma^2$ para $k=0,\dots,4$.

**Demostración · [Proposición 7.14](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-var-dif).** $\nabla^kZ_t=\sum_{j=0}^k(-1)^j\binom kjZ_{t-j}$. Su autocovarianza es $\gamma(h)=\sigma^2\sum_j(-1)^j\binom kj(-1)^{j+h}\binom k{j+h}=(-1)^h\sigma^2\sum_j\binom kj\binom k{k-j-h}=(-1)^h\sigma^2\binom{2k}{k-h}$, por la identidad de Vandermonde. Con $h=0$, $\binom{2k}k\sigma^2$; y $\rho(1)=-\binom{2k}{k-1}/\binom{2k}k=-k/(k+1)$. $\blacksquare$

∎

Hay cuatro síntomas de haber diferenciado de más. La varianza de la serie diferenciada **sube** en vez de bajar. La autocorrelación en el retardo 1 queda cerca de $-0{,}5$ o menos. El estimador de máxima verosimilitud del MA se pega a la frontera, $|\theta|\approx1$. Y los pronósticos pierden precisión sin ganar nada. Con la demanda ya diferenciada por estación, $\nabla_{12}\log y_t$ tiene varianza $0{,}000398$, una diferencia más ($\nabla\nabla_{12}\log y_t$) la baja a $0{,}000381$, y una más ($\nabla^2\nabla_{12}\log y_t$) la lleva a $0{,}001007$, 2,6 veces más, y la autocorrelación en el retardo 1 pasa de $-0{,}317$ a $-0{,}577$. El mínimo de la varianza está en dos diferencias en total, y ese es el criterio que se discute en el [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html).

*Diagrama: **Diferenciar de más.** Izquierda: la varianza de $\nabla^kZ_t$ en unidades de $\sigma^2$ para $k=0,\dots,4$: $1$, $2$, $6$, $20$ y $70$. Derecha: la autocorrelación de $\nabla^kZ_t$ (teórica) para $k=1,2,3$: en el retardo 1 vale $-0{,}5$; $-0{,}667$ y $-0{,}75$, y el resto de retardos sale del binomio.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-9))

*Diagrama: **La demanda, diferencia a diferencia.** El logaritmo de la demanda mensual de 2005 a 2024 y sus tres transformaciones: $\nabla\log y_t$ (la tendencia desaparece, queda la estación: autocorrelación $0{,}839$ en el retardo 12), $\nabla_{12}\log y_t$ y $\nabla\nabla_{12}\log y_t$ (media constante y varianza $0{,}000381$). El pico de abril a junio de 2020 marca el choque. Con una diferencia más la varianza se multiplica por 2,6.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#07-diagrama-10))

### Práctica (en la terminal): Simula una tendencia lineal más ruido y un paseo al azar con deriva, y compara su autocorrelación antes y después de diferenciar (Python y R)

Vas a simular las dos series con la misma semilla, medir su autocorrelación en niveles y en primeras diferencias, y ajustar un MA(1) a cada diferencia, para ver el $\theta=1$ de la proposición [Proposición 7.12](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-ma1-theta1). Trabaja en la carpeta `series` del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1.

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. Guarda este programa como `integrados.py`.

```
"""Cap. 7: diferenciar una tendencia determinística y un paseo al azar con deriva.
Uso: python integrados.py   (en la carpeta series, con el entorno activado; escribe integrados.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.stattools import acf

warnings.filterwarnings("ignore")
rng = np.random.default_rng(2026)
n = 200
t = np.arange(1, n + 1)
tendencia = 10 + 0.5 * t + rng.normal(size=n)          # tendencia lineal + ruido blanco
paseo = np.cumsum(0.5 + rng.normal(size=n))            # paseo al azar con deriva 0,5
banda = 1.96 / np.sqrt(n - 1)

def resumen(nombre, v):
    a = acf(v, nlags=20, fft=False)
    print(f"{nombre:<26} var {v.var(ddof=1):7.2f}  r1 {a[1]:6.3f}  r10 {a[10]:6.3f}  r20 {a[20]:6.3f}")
    return a

print(f"banda de ruido blanco con n = {n - 1}: ±{banda:.3f}\n")
a1 = resumen("tendencia + ruido", tendencia)
a2 = resumen("paseo con deriva", paseo)
d1 = np.diff(tendencia)
d2 = np.diff(paseo)
b1 = resumen("∇ tendencia + ruido", d1)
b2 = resumen("∇ paseo con deriva", d2)

# MA(1) ajustado a cada diferencia (statsmodels escribe 1 + θB: el signo es el contrario del del curso)
for nombre, v in (("∇ tendencia + ruido", d1), ("∇ paseo con deriva", d2)):
    m = ARIMA(v, order=(0, 0, 1), trend="c").fit()
    print(f"{nombre}: ma.L1 = {m.params[1]:.3f} (θ del curso = {-m.params[1]:.3f}), media = {m.params[0]:.3f}")

# diferenciar de más: el paseo, dos veces
d3 = np.diff(paseo, 2)
resumen("∇² paseo con deriva", d3)

fig, ejes = plt.subplots(2, 3, figsize=(12, 6))
for fila, (v, d, nombre) in enumerate(((tendencia, d1, "tendencia + ruido"), (paseo, d2, "paseo con deriva"))):
    ejes[fila, 0].plot(v, lw=1)
    ejes[fila, 0].set_title(nombre)
    for col, (w, tit) in enumerate(((v, "autocorrelación"), (d, "autocorrelación de ∇")), start=1):
        a = acf(w, nlags=20, fft=False)
        ejes[fila, col].bar(range(21), a, width=0.3)
        ejes[fila, col].axhline(banda, ls="--", c="gray")
        ejes[fila, col].axhline(-banda, ls="--", c="gray")
        ejes[fila, col].set_title(tit)
plt.tight_layout()
plt.savefig("integrados.png", dpi=120)
plt.show()
```

2. Córrelo:

```
python integrados.py
```

3. La misma práctica en R, con `stats` (no necesita paquetes). Guarda este programa como `integrados.R` y córrelo con `Rscript`, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador (gratis y sin registro). Los números salen distintos porque el generador de R no es el de NumPy.

```
# Cap. 7: diferenciar una tendencia determinística y un paseo al azar con deriva (solo stats)
set.seed(2026)
n <- 200
t <- 1:n
tendencia <- 10 + 0.5 * t + rnorm(n)        # tendencia lineal + ruido blanco
paseo <- cumsum(0.5 + rnorm(n))             # paseo al azar con deriva 0,5
banda <- 1.96 / sqrt(n - 1)
cat("banda de ruido blanco: +-", round(banda, 3), "\n\n")

resumen <- function(nombre, v) {
  a <- acf(v, lag.max = 20, plot = FALSE)$acf[, 1, 1]
  cat(sprintf("%-24s var %7.2f  r1 %6.3f  r10 %6.3f  r20 %6.3f\n", nombre, var(v), a[2], a[11], a[21]))
}
resumen("tendencia + ruido", tendencia)
resumen("paseo con deriva", paseo)
d1 <- diff(tendencia)
d2 <- diff(paseo)
resumen("diff tendencia + ruido", d1)
resumen("diff paseo con deriva", d2)

# MA(1) ajustado a cada diferencia: R escribe 1 + theta B (signo contrario al del curso)
for (nombre in c("tendencia + ruido", "paseo con deriva")) {
  v <- if (nombre == "tendencia + ruido") d1 else d2
  m <- arima(v, order = c(0, 0, 1))
  cat(sprintf("diff %s: ma1 = %.3f (theta del curso = %.3f), media = %.3f\n",
              nombre, coef(m)["ma1"], -coef(m)["ma1"], coef(m)["intercept"]))
}
resumen("diff2 paseo con deriva", diff(paseo, differences = 2))

par(mfrow = c(2, 3))
for (v in list(tendencia, paseo)) {
  plot(v, type = "l", main = "serie")
  acf(v, lag.max = 20, main = "autocorrelación")
  acf(diff(v), lag.max = 20, main = "autocorrelación de la diferencia")
}
```

```
Rscript integrados.R
```

**Qué observar:** que las dos series, en niveles, tienen autocorrelación enorme y que decae despacio ($0{,}983$ y $0{,}985$ en el retardo 1, $0{,}700$ y $0{,}701$ en el 20), aunque una sea una recta con ruido y la otra un paseo. Que al diferenciar, el paseo con deriva queda con varianza $0{,}99$ (casi $\sigma^2=1$: ruido blanco) y la tendencia más ruido con $2{,}32$ ($\approx2\sigma^2$) y autocorrelación $-0{,}512$ en el retardo 1 (la teórica es $-1/2$). Que el MA(1) ajustado a la diferencia de la tendencia da `ma.L1` $=-1{,}000$ (en la convención del curso, $\theta=1$: la frontera, no invertible), mientras que el del paseo da $0{,}193$ en `statsmodels` (con $\theta=-0{,}193$ en la convención del curso, un valor que casi no se distingue de cero). Y que diferenciar el paseo una segunda vez sube la varianza a $1{,}62$ y baja la autocorrelación a $-0{,}392$: sobrediferenciar. En R, con otros números (`set.seed(2026)`), pasa lo mismo: `ma1` sale $-1{,}000$ para la tendencia (con autocorrelación $-0{,}588$ en el retardo 1) y $-0{,}054$ para el paseo (varianza $0{,}95$). Si `plt.show()` no abre ventana, mira `integrados.png`.

## Ejercicios

**Ejercicio 7.1** ★☆☆. En un paseo al azar con $\sigma=1$, ¿cuánto vale la correlación entre $X_{10}$ y $X_{40}$? ¿Y entre $X_{100}$ y $X_{130}$? ¿Qué pasa con $\operatorname{Corr}(X_t,X_{t+h})$ cuando $t\to\infty$ con $h$ fijo?

**Pista.** Usa $\operatorname{Corr}(X_s,X_t)=\sqrt{s/t}$ con $s\le t$.

**Solución.** $\sqrt{10/40}=0{,}5$ y $\sqrt{100/130}\approx0{,}877$. Con $h$ fijo, $\sqrt{t/(t+h)}\to1$: cuanto más avanza el paseo, más se parecen dos instantes vecinos, y la autocorrelación depende de $t$.

**Ejercicio 7.2** ★☆☆. Los rendimientos diarios del índice tienen desviación típica $0{,}0111$. Con el modelo ARIMA(0, 1, 0), ¿qué tan ancho es el intervalo del 95 % para el logaritmo del índice 20 sesiones adelante? Dalo también en porcentaje del índice.

**Pista.** El error de predicción a $h$ pasos de un paseo al azar tiene varianza $h\sigma^2$.

**Solución.** La semiamplitud es $1{,}96\cdot0{,}0111\sqrt{20}=0{,}0973$. En el logaritmo, $\pm0{,}097$; en el índice, aproximadamente $\pm9{,}7\,\%$ del nivel esperado.

**Ejercicio 7.3** ★★☆. Con $\alpha=0{,}5$ y $\hat X_1=X_1=10$, aplica [(7.3)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-ses) a la serie $10,\ 12,\ 11,\ 15,\ 14$ y calcula $\hat X_2,\dots,\hat X_6$. Comprueba que $\hat X_6$ es el promedio ponderado de los cinco datos con los pesos de la forma desarrollada.

**Pista.** $\hat X_{t+1}=0{,}5X_t+0{,}5\hat X_t$, empezando con $\hat X_2=\hat X_1\cdot0{,}5+X_1\cdot0{,}5$. Los pesos de $X_5,X_4,X_3,X_2$ son $0{,}5$; $0{,}25$; $0{,}125$; $0{,}0625$ y el de $\hat X_2$, $0{,}5^4$.

**Solución.** $\hat X_2=10$; $\hat X_3=0{,}5\cdot12+0{,}5\cdot10=11$; $\hat X_4=0{,}5\cdot11+0{,}5\cdot11=11$; $\hat X_5=0{,}5\cdot15+0{,}5\cdot11=13$; $\hat X_6=0{,}5\cdot14+0{,}5\cdot13=13{,}5$. Como promedio, $0{,}5\cdot14+0{,}25\cdot15+0{,}125\cdot11+0{,}0625\cdot12+0{,}0625\cdot10=13{,}5$, y los pesos suman $1$.

**Ejercicio 7.4** ★★☆. Demuestra que para un ARIMA(1, 1, 0), $(1-\phi B)\nabla X_t=Z_t$, los pesos son $\psi_j=(1-\phi^{j+1})/(1-\phi)$. ¿A qué tienden? Interprétalo como el efecto a largo plazo de un choque.

**Pista.** Los $\chi_j$ del AR(1) son $\phi^j$, y por [(7.2)](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#eq:st07-psi) $\psi_j$ es su suma parcial.

**Solución.** $\psi_j=\sum_{i=0}^j\phi^i=(1-\phi^{j+1})/(1-\phi)$. Tiende a $1/(1-\phi)=\theta(1)/\phi(1)$ si $|\phi|<1$. Un choque unitario desplaza el nivel de largo plazo en $1/(1-\phi)$: con $\phi=0{,}5$ lo duplica, con $\phi=0{,}9$ lo multiplica por $10$.

**Ejercicio 7.5** ★★☆. Muestra que diferenciar dos veces una parábola $X_t=a+bt+ct^2+Z_t$ da un MA(2) con polinomio $(1-z)^2$ y calcula $\rho(1)$ y $\rho(2)$.

**Pista.** $\nabla^2$ de la parábola es la constante $2c$. El ruido queda como $Z_t-2Z_{t-1}+Z_{t-2}$.

**Solución.** $\nabla^2X_t=2c+Z_t-2Z_{t-1}+Z_{t-2}$, con polinomio $1-2z+z^2=(1-z)^2$. Las autocovarianzas son $\gamma(0)=6\sigma^2$, $\gamma(1)=-4\sigma^2$, $\gamma(2)=\sigma^2$: $\rho(1)=-2/3$ y $\rho(2)=1/6$, los valores de la proposición [Proposición 7.14](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-var-dif) con $k=2$.

**Ejercicio 7.6** ★★☆. Un MA(1) invertible $X_t=Z_t-\theta Z_{t-1}$ con $|\theta|<1$ tiene $\rho(1)=-\theta/(1+\theta^2)$. Demuestra que $|\rho(1)|<1/2$. ¿Qué dice eso de una autocorrelación muestral de $-0{,}58$ en una serie diferenciada?

**Pista.** $1+\theta^2-2|\theta|=(1-|\theta|)^2>0$.

**Solución.** $|\rho(1)|=|\theta|/(1+\theta^2)<1/2$ equivale a $(1-|\theta|)^2>0$, que es cierto si $|\theta|\ne1$. Un MA(1) invertible nunca llega a $|\rho(1)|=1/2$; ese valor es la frontera $|\theta|=1$. Una autocorrelación muestral de $-0{,}58$ (más allá de $-0{,}5$) es incompatible con un MA(1) y suele indicar sobrediferenciación de un proceso con más estructura (la demanda, con $\nabla^2\nabla_{12}$, dio $-0{,}577$).

**Ejercicio 7.7** ★★★. Demuestra que si $X_t=\sum_{s=1}^tZ_s$ (paseo al azar), la media muestral $\bar X_n$ no converge en media cuadrática a ninguna constante, calculando $\operatorname{Var}(\bar X_n)$. Compara con el ruido blanco.

**Pista.** $\bar X_n=\frac1n\sum_{t=1}^nX_t=\sum_{s=1}^n\frac{n-s+1}{n}Z_s$.

**Solución.** Los coeficientes de $Z_s$ son $(n-s+1)/n$, así que $\operatorname{Var}\bar X_n=\sigma^2\sum_{s=1}^n\left(\frac{n-s+1}n\right)^2=\frac{\sigma^2}{n^2}\sum_{k=1}^nk^2=\sigma^2\frac{(n+1)(2n+1)}{6n}\approx\frac{n\sigma^2}3\to\infty$. La media muestral del paseo se dispersa más cuanto más datos hay; con ruido blanco, $\operatorname{Var}\bar Z_n=\sigma^2/n\to0$. Por eso la ley de los grandes números del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) pide $\gamma(h)\to0$.

**Ejercicio 7.8** ★★★. Con la demanda (`series.py`), calcula la varianza de $\nabla_{12}\log y_t$, de $\nabla\nabla_{12}\log y_t$ y de $\nabla^2\nabla_{12}\log y_t$ y la autocorrelación en el retardo 1 de cada una. ¿Dónde se detiene la regla de «diferenciar mientras baje la varianza»?

**Pista**

`ly = np.log(demanda())`; `ly.diff(12)`, `ly.diff(12).diff()` y `ly.diff(12).diff().diff()`; `.var()` y `acf(..., nlags=1)`.

**Solución.** Salen varianzas $0{,}000398$, $0{,}000381$ y $0{,}001007$, y autocorrelaciones en el retardo 1 de $0{,}519$, $-0{,}317$ y $-0{,}577$. La varianza baja un poco hasta $\nabla\nabla_{12}$ y salta en la siguiente (2,6 veces): la regla se detiene en dos diferencias en total, y la autocorrelación pasada de $-0{,}5$ lo confirma.

**Ejercicio 7.9** ★★★. Demuestra que el límite $\theta\to1$ del IMA(1,1) $\nabla X_t=(1-\theta B)Z_t$ es una constante más ruido: si $X_t=\mu+Z_t$ con ruido blanco, entonces $\nabla X_t=Z_t-Z_{t-1}$. ¿Qué pronostica el suavizamiento exponencial con $\alpha\to0$ y por qué?

**Pista.** Compara $1-\theta B$ con $\theta=1$ y el pronóstico $\hat X_{n+1}=\alpha X_n+(1-\alpha)\hat X_n$ con $\alpha$ cerca de 0.

**Solución.** $\nabla(\mu+Z_t)=Z_t-Z_{t-1}$, el MA(1) con $\theta=1$. Con $\alpha\to0$ la recursión casi no corrige: $\hat X_{n+1}\approx\hat X_n$, es decir, el pronóstico es el promedio de casi todo el pasado (pesos $\alpha(1-\alpha)^j$ casi planos), el mejor predictor de una constante más ruido. El precio es que la raíz del MA está en el círculo y el modelo deja de ser invertible, como en la proposición [Proposición 7.12](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html#st07-ma1-theta1).

## Con la IA

### Prompt para la IA: Revisa si diferencié de más

```
Te paso una serie (descripción y frecuencia), el número de diferencias que apliqué y la varianza y la autocorrelación en el retardo 1 de la serie original y de cada diferenciada. Dime, en este orden: si la varianza subió en algún paso; si la autocorrelación en el retardo 1 está cerca o más allá de $-0{,}5$; si el MA estimado está cerca de $|\theta|=1$; si pudo ser una tendencia determinística y no un paseo al azar; y cómo lo comprobarías (por ejemplo, ajustando las dos alternativas y comparando los intervalos de pronóstico).
```

## La idea clave

Un proceso integrado se vuelve estacionario al diferenciarlo: $\phi(B)(1-B)^dX_t=\theta(B)Z_t$ con una raíz unitaria de multiplicidad $d$. Su forma de *shocks* tiene pesos $\psi_j$ que son sumas parciales y **no son sumables** (la varianza crece como $t$), y su forma invertida tiene pesos $\pi_j$ que suman cero, de modo que el pronóstico es un promedio ponderado del pasado de pesos unitarios. El IMA(1,1) con $\alpha=1-\theta$ es el suavizamiento exponencial, el predictor óptimo, con error $\sigma^2[1+(h-1)\alpha^2]$ que crece con el horizonte. Con tendencia determinística un choque se olvida como $\phi^h$ y la banda del pronóstico se acota; con tendencia estocástica un choque deja un cambio de nivel permanente y la banda se abre como $\sqrt h$. Y diferenciar de más agrega al MA una raíz unitaria: la varianza sube y la autocorrelación en el retardo 1 se acerca a $-1/2$ o la pasa.

*Una raíz unitaria hace que los choques no se olviden; diferenciar la quita.*

## Pruébate

### Pruébate

- **¿Por qué el paseo al azar no es estacionario?**
  Respuesta: Porque $\operatorname{Var}X_t=t\sigma^2$ depende de $t$ y crece sin cota; la correlación entre dos instantes también depende de $t$.
- **¿Qué es una raíz unitaria y qué hace diferenciar con ella?**
  Respuesta: Es una raíz $z=1$ del polinomio autorregresivo, $(1-B)$ como factor; diferenciar $d$ veces quita las $d$ raíces unitarias y deja un ARMA estacionario.
- **¿Por qué los pesos ψ de un ARIMA no son sumables?**
  Respuesta: Son las sumas parciales de los de su ARMA y tienden a $\theta(1)/\phi(1)\ne0$; si fueran sumables, la identidad $\phi(z)(1-z)^d\psi(z)=\theta(z)$ evaluada en $z=1$ daría $\theta(1)=0$.
- **¿Qué relación hay entre $\alpha$ del suavizamiento exponencial y $\theta$ del IMA(1,1)?**
  Respuesta: $\alpha=1-\theta$, y el predictor es plano con error $\sigma^2[1+(h-1)\alpha^2]$.
- **¿En qué se distinguen un choque en una serie con tendencia determinística y en un paseo al azar?**
  Respuesta: En la primera el efecto decae como $\phi^h$ y se olvida; en el paseo se queda para siempre y el pronóstico parte del nuevo nivel.
- **¿Qué MA aparece al diferenciar una recta más ruido blanco, y por qué importa?**
  Respuesta: Un MA(1) con $\theta=1$ y $\rho(1)=-1/2$; su raíz está sobre el círculo unitario y no es invertible.
- **¿Cómo se nota que se diferenció de más?**
  Respuesta: La varianza sube, la autocorrelación en el retardo 1 pasa de $-0{,}5$ y el MA estimado se pega a $|\theta|=1$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se demuestra que la forma reducida del modelo de nivel local es un IMA(1,1) con $\theta$ entre 0 y 1?
   Pista: busca «local level model state space ARIMA(0,1,1) equivalent».
2. ¿Qué pasa con la distribución del estimador de máxima verosimilitud de $\theta$ cuando el verdadero valor está en la frontera $\theta=1$ (el *pile-up problem*)?
   Pista: busca «MA unit root pile-up problem maximum likelihood».
3. ¿Qué son el suavizamiento de Holt y el de Holt-Winters, y a qué ARIMA equivale el primero?
   Pista: busca «Holt linear trend ARIMA(0,2,2) equivalence».
4. ¿Cómo evitan la regresión espuria las diferencias o la cointegración?
   Pista: busca «Granger Newbold spurious regression random walks».
5. ¿Qué es la descomposición de Beveridge y Nelson de una serie integrada en una tendencia estocástica y un ciclo?
   Pista: busca «Beveridge-Nelson decomposition trend cycle».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · Hyndman y Athanasopoulos, el libro libre en línea; el repositorio tiene su fuente y el enlace a la versión web, con los capítulos de ARIMA y de suavizamiento exponencial (Holt y Holt-Winters, y su versión en espacio de estados), en inglés
- [Autoregressive integrated moving average](https://en.wikipedia.org/wiki/Autoregressive_integrated_moving_average) · el modelo y su notación, en inglés
- [Unit root](https://en.wikipedia.org/wiki/Unit_root) · raíces unitarias, tendencia determinística y estocástica y pruebas, en inglés
- [Exponential smoothing](https://en.wikipedia.org/wiki/Exponential_smoothing) · el suavizamiento exponencial y su relación con el IMA(1,1), en inglés
- [statsmodels: SimpleExpSmoothing](https://www.statsmodels.org/stable/generated/statsmodels.tsa.holtwinters.SimpleExpSmoothing.html) · el suavizamiento simple en Python
- [R: arima](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/arima.html) · el ajuste de ARIMA de stats, con order = c(p, d, q)

---

# Procesos estacionales: SARIMA

*La demanda de electricidad de agosto se parece a la de agosto del año pasado más que a la de julio: la dependencia no solo viene del mes anterior, también de doce meses atrás. Este capítulo distingue la estación **determinística** (un patrón fijo más ruido) de la **estocástica** (un patrón que se va corriendo) y muestra que la diferencia estacional trata a la primera como una media móvil estacional con $\Theta=1$, no invertible, y a la segunda con $\Theta<1$. Después se demuestra qué huella dejan en la autocorrelación los procesos puramente estacionales (un AR estacional da picos que decaen en 12, 24 y 36 y una parcial que se corta en 12), se construye el modelo multiplicativo SARIMA$(p,d,q)(P,D,Q)_s$ con el producto de polinomios en $B$ y en $B^{s}$, y se calcula por completo la autocorrelación del **modelo de las líneas aéreas**, $\nabla\nabla_{12}\log x_t=(1-\theta B)(1-\Theta B^{12})Z_t$: solo es distinta de cero en los retardos 1, 11, 12 y 13, con $\rho(11)=\rho(13)=\rho(1)\rho(12)$. Con los pasajeros de Box y Jenkins las estimaciones son $\hat\theta=0{,}4017$ y $\hat\Theta=0{,}5567$, y la demanda eléctrica tiene la misma huella en su correlograma.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html) se vio que la diferencia estacional $\nabla_s=1-B^s$ anula una estación fija, y en el [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) que $\nabla=1-B$ y la integración llevan a los modelos **ARIMA** (*autoregressive integrated moving average*, autorregresivo integrado de media móvil). Aquí las dos ideas se juntan: la dependencia que se repite cada $s$ periodos ($s=12$ en una serie mensual) se modela con **los mismos polinomios de los caps. [4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) y [5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html), evaluados en $B^s$**, y se multiplican por los de la dependencia de un mes al siguiente. El resultado es el modelo **SARIMA** (*seasonal ARIMA*, ARIMA estacional). Es la pieza que faltaba para que la demanda eléctrica, con su pico de verano, entre al ciclo de Box y Jenkins de los caps. [9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html), [10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) y [11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html). En este capítulo la demanda es un ejemplo: no se le ajusta todavía el modelo final.

*Diagrama: **Del dato al modelo estacional.** Cinco pasos: mirar el perfil de cada año, transformar, quitar la estación con $\nabla_{12}$, quitar la tendencia con $\nabla$ y leer el correlograma de lo que queda. A la derecha, lo que sale con la demanda: la desviación típica baja de $0{,}2023$ a $0{,}0199$ con la diferencia estacional y a $0{,}0195$ con las dos, y el correlograma final tiene picos en 1, 11, 12 y 13.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-1))

## El concepto de estacionalidad y sus tipos: determinística y estocástica

> **Imagínalo así.** La fiesta del pueblo cae siempre el mismo fin de semana de agosto: así de fija es una estación **determinística**. Pero hay fiestas que se corren: un año se adelantan, otro se atrasan, y el que organiza no sabe cuándo caerá la siguiente. Esa es la estación **estocástica**. Las dos «se repiten cada año»; lo que cambia es cuánto se puede confiar en que el patrón de este año sea el del año pasado.

Una serie tiene **estacionalidad** (*seasonality*) de periodo $s$ cuando su comportamiento se repite, en parte, cada $s$ observaciones: $s=12$ en datos mensuales, $s=4$ en trimestrales, $s=7$ en diarios con ciclo semanal. Hay dos maneras de pensar esa repetición.

**Definición 8.1** (estacionalidad determinística y estocástica). Una serie $\{X_t\}$ tiene **estacionalidad determinística** (*deterministic seasonality*) de periodo $s$ si

$$
X_t=m_t+s_t+Y_t,\qquad s_{t+s}=s_t,\quad s_1+\cdots+s_s=0,\tag{8.1}
$$

con $m_t$ una tendencia, $s_t$ un patrón fijo de periodo $s$ y $\{Y_t\}$ estacionario. Tiene **estacionalidad estocástica** (*stochastic seasonality*) cuando el patrón cambia con el tiempo; el modelo más sencillo es el **paseo al azar estacional** (*seasonal random walk*)

$$
X_t=S_t+Z_t,\qquad S_t=S_{t-s}+\omega_t,\tag{8.2}
$$

con $\omega_t$ y $Z_t$ independientes, ambos **ruido blanco** (RB, *white noise*), $\omega_t\sim\mathrm{RB}(0,\sigma_\omega^2)$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$: cada mes es el del año pasado más una perturbación.

El patrón fijo de [(8.1)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-det) se estima con indicadoras por mes o con ondas seno y coseno (cap. 2). El paseo al azar estacional es el hermano del [paseo al azar](https://aaramirez.github.io/mate-procesos-estocasticos/02-paseo-al-azar.html) del cap. 7, con paso $s$ en lugar de 1: no tiene un patrón propio al que volver. La diferencia estacional trata a los dos de manera distinta, y de ahí sale el parámetro $\Theta$ del resto del capítulo.

**Proposición 8.2** (la diferencia estacional de una estación determinística). Sea $X_t=s_t+Z_t$ con $s_{t+s}=s_t$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Entonces $W_t=\nabla_sX_t=Z_t-Z_{t-s}$ es estacionaria, con

$$
\gamma_W(0)=2\sigma^2,\qquad\gamma_W(\pm s)=-\sigma^2,\qquad\gamma_W(h)=0\ \text{en los demás retardos},
$$

es decir, $\rho_W(s)=-\tfrac12$. Es una media móvil estacional $(1-\Theta B^s)Z_t$ con $\Theta=1$ (aquí $\Theta>0$ con el signo menos de Box y Jenkins; ver la sección 4), y **no es invertible**: $Z_t$ no se puede escribir como una serie convergente de los $W_{t-j}$.

**Demostración · [Proposición 8.2](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-det).** Como $s_t-s_{t-s}=0$, $\nabla_sX_t=Z_t-Z_{t-s}$. La media es 0 y $\gamma_W(h)=\operatorname{Cov}(Z_t-Z_{t-s},Z_{t+h}-Z_{t+h-s})$. En $h=0$ solo sobreviven los dos cuadrados: $2\sigma^2$. En $h=\pm s$ solo se cruza $Z_{t-s}$ con $Z_{t}$ (o al revés), con signo menos: $-\sigma^2$. En cualquier otro $h$ no hay índices en común y la covarianza es 0. Entonces $\rho_W(s)=-\sigma^2/(2\sigma^2)=-\tfrac12$. Si fuera invertible, el inverso formal sería $Z_t=\sum_{j\ge0}W_{t-js}$, pero las sumas parciales valen $\sum_{j=0}^{k-1}W_{t-js}=Z_t-Z_{t-ks}$ (se anulan por pares) y $Z_{t-ks}$ no tiende a 0 en media cuadrática (su varianza es siempre $\sigma^2$): la serie no converge. $\blacksquare$

∎

Esto es una **sobrediferenciación** (cap. 7): se quitó una estación que ya era fija y se pagó con una media móvil estacional con raíz sobre el círculo unidad. La estación estocástica da un resultado distinto.

**Proposición 8.3** (la diferencia estacional de una estación estocástica). En el modelo [(8.2)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-sto), sea $r=\sigma_\omega^2/\sigma^2$. Entonces $W_t=\nabla_sX_t=\omega_t+Z_t-Z_{t-s}$ es estacionaria, con $\gamma_W(0)=\sigma_\omega^2+2\sigma^2$, $\gamma_W(\pm s)=-\sigma^2$ y cero en los demás retardos:

$$
\rho_W(s)=-\frac{1}{2+r}.\tag{8.3}
$$

Tiene las mismas autocovarianzas que una media móvil estacional $(1-\Theta B^s)e_t$ (con el signo de la sección 4) con $e_t\sim\mathrm{RB}(0,\sigma_e^2)$ y $0<\Theta\le1$ fijado por $r=(1-\Theta)^2/\Theta$. Con $r=0$ (sin deriva) es la proposición anterior, $\Theta=1$; cuando $r$ crece, $\Theta$ baja hacia 0.

**Demostración · [Proposición 8.3](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-sto).** Como $\omega_t$ es independiente de $Z$, la varianza suma las tres: $\sigma_\omega^2+\sigma^2+\sigma^2$. El único par de términos que se repite entre $W_t$ y $W_{t+s}$ es $-Z_{t-s+s}=-Z_t$ de $W_{t+s}$ con $+Z_t$ de $W_t$: covarianza $-\sigma^2$; las $\omega$ no se repiten. Un $(1-\Theta B^s)e_t$ tiene $\gamma(0)=\sigma_e^2(1+\Theta^2)$ y $\gamma(s)=-\Theta\sigma_e^2$. Igualando, $\Theta\sigma_e^2=\sigma^2$ y $(1+\Theta^2)\sigma_e^2=\sigma_\omega^2+2\sigma^2$; el cociente da $(1+\Theta^2)/\Theta=r+2$, o sea $r=(1-\Theta)^2/\Theta$. Para cada $r\ge0$ hay una sola solución en $(0,1]$ (la otra es $1/\Theta$); que el proceso $W$ tiene esa representación con ruido blanco $e_t$ se justifica con la generadora de autocovarianzas del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html), como en el par de MA(1) con $\theta$ y $1/\theta$. $\blacksquare$

∎

De la ecuación [(8.3)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-rho-s) sale una lectura útil: **$\Theta$ mide qué tan fija es la estación**. Cerca de 1, la estación casi no se mueve y la diferencia estacional la sobrediferencia; cerca de 0, la estación se mueve tanto que diferenciar es lo correcto. Con los pasajeros de Box y Jenkins, $\hat\Theta=0{,}5567$ equivale, si la estación fuera un paseo al azar estacional más ruido, a $r=0{,}353$: una deriva con $35\,\%$ de la varianza del ruido.

*Diagrama: **Dos maneras de repetirse cada año.** Diez años de un perfil mensual simulado (semilla 2026), cada año una curva, los más recientes más oscuros. A la izquierda, un patrón fijo más ruido: las curvas forman una banda. A la derecha, un paseo al azar estacional: las curvas se separan y el patrón cambia de forma. Debajo, qué le hace $\nabla_{12}$ a cada una.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-2))

*Diagrama: **El parámetro $\Theta$ como medida de cuánto se mueve la estación.** Con una estación que es un paseo al azar estacional más ruido y $r$ la varianza de la deriva relativa a la del ruido, $\Theta=1$ si $r=0$ ($\rho_W(12)=-0{,}5$), $\Theta=0{,}382$ si $r=1$ ($\rho_W(12)=-\tfrac13$) y $\Theta\to0$ si $r\to\infty$. El valor de los pasajeros, $0{,}5567$, queda en $r=0{,}353$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-10))

**Con la demanda.** Para ver el patrón de cada año sin la tendencia se resta del logaritmo su media móvil $2\times12$ (cap. 2): lo que queda es el efecto de cada mes sobre el nivel de su año. En los 18 años de 2006 a 2023 las curvas casi coinciden. Agosto sube en promedio $9{,}6\,\%$ sobre el nivel del año, con una desviación entre años de $1{,}0$ puntos; enero baja $4{,}2\,\%$, también con $1{,}0$ puntos. En proporción la estación es casi fija. En gigavatios hora, no: agosto supera a la media de su año en $346$ GWh en 2005, en $465$ en 2014 y en $656$ en 2024, porque el nivel sube y la estación es **multiplicativa**. Por eso el curso trabaja con $\log y_t$ (cap. 9): en logaritmos la amplitud estacional deja de crecer y $\Theta$ cerca de 1 es posible.

*Diagrama: **La estación de la demanda es fija en proporción y crece en cantidad.** A la izquierda, el efecto de cada mes sobre el nivel del año, de 2006 a 2023: las 18 curvas casi coinciden. A la derecha, agosto menos la media del año en GWh: $346$, $465$ y $656$ en 2005, 2014 y 2024.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-3))

> **Laboratorio interactivo: Estacionalidad determinística frente a estocástica: sube la deriva de la estación y mira cómo cambia el patrón de un año a otro**
>
> A la izquierda, diez años de una estación fija más ruido. A la derecha, la misma serie con una deriva de la estación, de varianza $r$ veces la del ruido, o la demanda real. Debajo, la autocorrelación de la diferencia estacional, con su valor teórico $-1/(2+r)$ en el retardo 12. ¿Con qué $r$ se ve que el patrón se corre? ¿Qué $\Theta$ implica la autocorrelación muestral y qué tan lejos queda del valor de los pasajeros? ¿La demanda real se parece más a la izquierda o a la derecha?
>
> Las dos series comparten el mismo ruido y el mismo patrón inicial; solo cambia la deriva de la estación en el panel de la derecha. Sube r y mira cómo los años se separan y cómo el valor del retardo 12 de la diferencia estacional se acerca a cero (Θ baja de 1 hacia 0). Con la demanda real compara cuánto se separan los años.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-2

Una estación estocástica no se pronostica como una fija: el error incluye la deriva acumulada, que crece con los años hacia adelante (cap. [11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html)). Qué tan fija es la de una serie concreta se decide con los perfiles por año y con el $\Theta$ estimado (cap. 10).

## Autocorrelación y autocorrelación parcial de procesos estacionales

> **Imagínalo así.** Un eco en un valle tarda un tiempo fijo en volver. Si gritas una vez, oyes un eco a los 12 segundos, otro más débil a los 24 y uno más débil a los 36; entre un eco y otro, silencio. Un **AR** (*autoregressive*, autorregresivo) estacional es un eco de periodo 12, y un **MA** (*moving average*, media móvil) estacional es un eco que se oye una sola vez.

Se llama **proceso estacional puro** de periodo $s$ al que solo usa los retardos múltiplos de $s$. Es el AR y el MA de los caps. 4 y 5 con $B$ reemplazado por $B^s$. Los resultados son los mismos con el reloj de $s$ en $s$.

**Proposición 8.4** (la autocorrelación del AR estacional). Sea $X_t=\Phi X_{t-s}+Z_t$ con $|\Phi|<1$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$. La única solución estacionaria es $X_t=\sum_{j\ge0}\Phi^jZ_{t-js}$ y tiene

$$
\rho(ks)=\Phi^{k}\ (k\ge0),\qquad\rho(h)=0\ \text{si $h$ no es múltiplo de $s$}.\tag{8.4}
$$

Su autocorrelación parcial es $\phi_{ss}=\Phi$ y $\phi_{hh}=0$ para todo $h\ne s$ (con $h\ge1$).

**Demostración · [Proposición 8.4](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-sar).** La serie $\sum_j\Phi^jZ_{t-js}$ converge en media cuadrática porque $\sum_j\Phi^{2j}<\infty$ (cap. 3) y satisface la ecuación: $\Phi X_{t-s}+Z_t=\sum_{j\ge1}\Phi^{j}Z_{t-js}+Z_t=X_t$. Es el proceso lineal de pesos $\psi_{js}=\Phi^j$ y $\psi_i=0$ si $s\nmid i$. Por la fórmula $\gamma(h)=\sigma^2\sum_i\psi_i\psi_{i+h}$ (cap. 4), si $h$ no es múltiplo de $s$ no hay dos pesos no nulos a distancia $h$ y $\gamma(h)=0$; si $h=ks$, $\gamma(ks)=\sigma^2\sum_j\Phi^j\Phi^{j+k}=\sigma^2\Phi^k/(1-\Phi^2)$, y al dividir por $\gamma(0)=\sigma^2/(1-\Phi^2)$ queda $\Phi^k$. Para la parcial, si $h<s$ todas las autocorrelaciones $\rho(1),\dots,\rho(h)$ valen 0, luego $\Gamma_h=I$ y el vector del lado derecho de las ecuaciones de predicción es $0$: $\phi_{hh}=0$. En $h=s$ el vector es $(0,\dots,0,\Phi)$ con $\Gamma_s=I$, así que $\phi_{ss}=\Phi$. Para $h>s$, el proceso es un AR($s$) (con $\phi_s=\Phi$ y los demás coeficientes nulos) y la parcial de un AR($p$) se anula después de $p$ (cap. 3). $\blacksquare$

∎

Para el **MA estacional** $X_t=Z_t-\Theta Z_{t-s}$ pasa lo simétrico: $\rho(s)=-\Theta/(1+\Theta^2)$ y cero en los demás retardos, y la parcial decae **en los múltiplos de $s$**. Con $\Theta=0{,}7$ y $s=12$, la parcial vale $-0{,}470$, $-0{,}283$ y $-0{,}186$ en los retardos 12, 24 y 36 y exactamente cero en los demás: un MA estacional es doce MA(1) intercalados, uno por cada mes del año, sin relación entre sí. El cuadro resume lo que se busca en un correlograma.

*Diagrama: **Patrones teóricos de los procesos estacionales puros ($s=12$).** AR estacional con $\Phi=0{,}7$: la autocorrelación decae como $\Phi^k$ en 12, 24 y 36 y la parcial se corta en 12. MA estacional con $\Theta=0{,}7$: la autocorrelación se corta en 12 y la parcial decae en múltiplos de 12. Es el cuadro de los AR y MA del cap. 4 con los retardos multiplicados por 12.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-6))

> **Laboratorio interactivo: Un AR estacional puro: mueve $\Phi$ y mira la autocorrelación con picos en 12, 24 y 36 que decaen, y la parcial que se corta en 12**
>
> Simulas $x_t=\Phi x_{t-12}+Z_t$ con semilla 2026. Primero apuestas dónde se corta la autocorrelación parcial (tras el retardo 12, 24 o 36); después la revelas y comparas la teórica ($\Phi$ en 12 y cero en los demás) con la muestral. ¿Qué pasa con el signo de los picos si $\Phi<0$? ¿Cuánto tarda en decaer con $\Phi=0{,}95$? ¿Con cuántos datos se distinguen bien los picos de la banda?
>
> El proceso es x_t = Φ x_t−12 + Z_t. Antes de revelar la autocorrelación parcial, apuesta con el deslizador dónde se corta: después del retardo 12, 24 o 36. La autocorrelación se ve desde el inicio.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-4

En un modelo **mixto**, con parte regular y parte estacional, el patrón se combina: la autocorrelación en los retardos cercanos a un múltiplo de 12 repite la forma de la parte regular. Con la demanda en niveles, $r_1=0{,}972$, $r_6=0{,}794$ y $r_{12}=0{,}867$: una autocorrelación que decae muy lento y ondula, que no se puede leer así porque la tendencia la domina. Antes de buscar el patrón hay que diferenciar, que es el tema de la siguiente sección.

## La diferenciación estacional

> **Imagínalo así.** Para saber si un mes fue bueno hay dos comparaciones: contra el mes anterior (que mezcla estación y tendencia) o contra **el mismo mes del año pasado** (que ya no tiene estación). La diferencia estacional hace la segunda: resta a cada dato el de hace un año.

La **diferencia estacional** (*seasonal difference*) de periodo $s$ es $\nabla_sX_t=X_t-X_{t-s}=(1-B^s)X_t$. Sobre el logaritmo de una serie mensual, $\nabla_{12}\log y_t$ es la tasa de crecimiento anual continua: un cambio de $0{,}0316$ es un crecimiento de $3{,}2\,\%$ respecto al mismo mes del año anterior (con la demanda, la media de $\nabla_{12}\log y_t$ es $0{,}0316$). Se factoriza como

$$
1-B^s=(1-B)(1+B+\cdots+B^{s-1}),\tag{8.5}
$$

una diferencia regular por una suma de $s$ términos consecutivos: la suma de un año completo, que es la que elimina la estación.

**Proposición 8.5** (qué anulan las diferencias). Si $x_t=a+bt+s_t$ con $s_{t+s}=s_t$, entonces $\nabla_sx_t=bs$ (constante) y $\nabla\nabla_sx_t=0$. Más en general, $\nabla_s$ anula todo patrón de periodo $s$ y $\nabla\nabla_s$ anula, además, toda tendencia lineal.

**Demostración · [Proposición 8.5](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-dif).** $\nabla_sx_t=b\,t+s_t-b(t-s)-s_{t-s}=bs+(s_t-s_{t-s})=bs$, porque $s_t=s_{t-s}$. Una constante tiene diferencia regular 0: $\nabla(bs)=0$. $\blacksquare$

∎

[Proposición 8.5](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-dif) es la versión determinística de lo que se usa en la práctica: después de $\nabla_s$, una tendencia lineal queda como constante; si quedó una tendencia que se mueve (como en la demanda), se aplica además $\nabla$. Con los **pasajeros**, la desviación típica del logaritmo es $0{,}4415$, la de $\nabla_{12}$ vale $0{,}0616$ y la de $\nabla\nabla_{12}$ baja a $0{,}0458$, así que la segunda diferencia ayuda mucho. Con la **demanda**: $0{,}2023$, $0{,}0199$ y $0{,}0195$, una mejora mínima. La decisión se hace con las pruebas del cap. 9; aquí interesa qué patrón deja cada una: la autocorrelación de $\nabla_{12}\log y_t$ de la demanda tiene $r_1=0{,}519$, $r_2=0{,}345$ y $r_3=0{,}277$, un decaimiento lento que pide $\nabla$, y la de $\nabla\nabla_{12}\log y_t$ tiene los picos de las líneas aéreas, $r_1=-0{,}317$ y $r_{12}=-0{,}451$.

*Diagrama: **Quitar la estación y la tendencia de la demanda.** Tres paneles: $\log y_t$ con tendencia y estación (desviación típica $0{,}2023$), $\nabla_{12}\log y_t$ (la tasa de crecimiento anual, $0{,}0199$) y $\nabla\nabla_{12}\log y_t$ (oscila alrededor de cero, $0{,}0195$). El choque de 2020 aparece como una caída y, un año después, como un rebote: la diferencia estacional compara con el mismo mes del año anterior.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-4))

**Las raíces de $1-B^s$.** Un polinomio de grado $s$ tiene $s$ raíces. En $1-z^s=0$ son las raíces $s$-ésimas de la unidad, y todas están sobre el círculo unidad.

**Proposición 8.6** (las raíces de la diferencia estacional). Las raíces de $1-z^s$ son $z_k=e^{2\pi ik/s}$, $k=0,1,\dots,s-1$: son $s$, distintas y de módulo 1. La raíz $z_0=1$ es la de la diferencia regular; las otras $s-1$ son **raíces unitarias estacionales**, y la de índice $k$ corresponde a un ciclo de $k$ repeticiones por año, de periodo $s/k$ periodos.

**Demostración · [Proposición 8.6](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-raices).** $z^s=1$ implica $|z|=1$, así que $z=e^{i\alpha}$ con $z^s=e^{is\alpha}=1$, es decir $s\alpha=2\pi k$ con $k$ entero: $\alpha=2\pi k/s$, y hay $s$ valores distintos de $\alpha$ en $[0,2\pi)$. Son todas, porque el polinomio tiene grado $s$. La onda $\cos(2\pi kt/s)$ completa $k$ ciclos cada $s$ periodos, o sea su periodo es $s/k$. $\blacksquare$

∎

Con $s=12$ las raíces estacionales dan ciclos de $12$, $6$, $4$, $3$, $2{,}4$ y $2$ meses (las raíces conjugadas comparten ciclo): son las **frecuencias estacionales** del [periodograma](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html) de la demanda, cuyos picos están en $0{,}0837$ y $0{,}167$ ciclos por mes. La diferencia $\nabla_{12}$ las quita todas a la vez, lo que es una forma fuerte de decir que **toda la estación es raíz unitaria**; si solo algunas lo fueran, existen pruebas por frecuencia (las **HEGY**, por las iniciales de Hylleberg, Engle, Granger y Yoo, que no se desarrollan aquí).

*Diagrama: **Las doce raíces de $1-z^{12}$ y las de $1-\Theta z^{12}$.** A la izquierda, las raíces de la diferencia estacional, todas sobre el círculo unidad: la regular $z=1$ y once estacionales con periodos de 12, 6, 4, 3, $2{,}4$ y 2 meses. A la derecha, las de $1-\Theta z^{12}$ para $\Theta=1$, $0{,}95$ y $0{,}5567$: están a distancia $\Theta^{-1/12}$ del origen, que es $1$, $1{,}0043$ y $1{,}0500$. Con $\Theta<1$ quedan fuera del círculo y la media móvil estacional es invertible.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-5))

## El modelo multiplicativo SARIMA(p, d, q)(P, D, Q)ₛ

> **Imagínalo así.** Un año tiene meses y los meses tienen años. Un modelo aditivo pone dos relojes sobre el mismo cuadrante; un modelo **multiplicativo** pone un reloj dentro del otro: un mes se parece a su vecino y, además, a sí mismo hace un año, y a la vez al vecino de hace un año. Ese último vínculo, el tercero, no cuesta ningún parámetro nuevo.

Un modelo **ARMA** (*autoregressive moving average*, autorregresivo de media móvil) con polinomios regulares en $B$ y otro con polinomios estacionales en $B^s$ se **multiplican**.

**Definición 8.7** (el modelo SARIMA). Sea $s$ el periodo, $\phi(z)=1-\phi_1z-\cdots-\phi_pz^p$ y $\theta(z)=1+\theta_1z+\cdots+\theta_qz^q$ los polinomios regulares, y

$$
\Phi(z)=1-\Phi_1z-\cdots-\Phi_Pz^P,\qquad\Theta(z)=1+\Theta_1z+\cdots+\Theta_Qz^Q
$$

los estacionales. El proceso $\{X_t\}$ es un **SARIMA**$(p,d,q)(P,D,Q)_s$ (*seasonal ARIMA*) si $W_t=\nabla^d\nabla_s^DX_t$ satisface

$$
\phi(B)\,\Phi(B^s)\,W_t=\theta(B)\,\Theta(B^s)\,Z_t,\qquad Z_t\sim\mathrm{RB}(0,\sigma^2).\tag{8.6}
$$

Los dos factores de cada lado se multiplican **como polinomios**: $\phi(B)\Phi(B^s)$ es un polinomio de grado $p+sP$ en $B$, y no hay un parámetro por cada retardo, solo $p+P+q+Q$. En la forma sin diferencias, $W_t$ es un ARMA de ese polinomio.

**El signo de $\theta$ y $\Theta$ en el resto del curso.** En la definición general los coeficientes de la media móvil entran con signo más. En los modelos de los caps. 8 a 11 se usa la costumbre de Box y Jenkins para el modelo de las líneas aéreas: $(1-\theta B)(1-\Theta B^{12})$ con $\theta,\Theta>0$, es decir, $\theta_1=-\theta$ y $\Theta_1=-\Theta$. Las bibliotecas usan la forma general: `statsmodels` reporta `ma.L1`$=-0{,}4017$ y `ma.S.L12`$=-0{,}5567$ para lo que aquí es $\theta=0{,}4017$ y $\Theta=0{,}5567$, y R (`arima`) reporta `ma1` y `sma1` también con el signo menos. Es el mismo modelo.

**Proposición 8.8** (causalidad e invertibilidad del ARMA estacional). El **SARMA** (*seasonal ARMA*) estacionario $\phi(B)\Phi(B^s)W_t=\theta(B)\Theta(B^s)Z_t$ es, si $\tilde\phi=\phi(z)\Phi(z^s)$ y $\tilde\theta=\theta(z)\Theta(z^s)$ no tienen raíces comunes, **causal** (*causal*) si y solo si $\phi(z)\ne0$ y $\Phi(z)\ne0$ para $|z|\le1$, y es **invertible** (*invertible*) si y solo si $\theta(z)\ne0$ y $\Theta(z)\ne0$ para $|z|\le1$.

**Demostración · [Proposición 8.8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-causal).** El polinomio autorregresivo del proceso es $\tilde\phi(z)=\phi(z)\Phi(z^s)$ y el de media móvil, $\tilde\theta(z)=\theta(z)\Theta(z^s)$. Por el criterio del cap. 5, el proceso es causal si y solo si $\tilde\phi(z)\ne0$ en $|z|\le1$ (si no hay raíces en común con $\tilde\theta$, que se supone). Un producto se anula si y solo si se anula algún factor, así que basta ver cuándo se anula $\Phi(z^s)$: $\Phi(z^s)=0$ si y solo si $w=z^s$ es raíz de $\Phi$, y entonces $|z|=|w|^{1/s}$. Como $s\ge1$, $|z|\le1$ si y solo si $|w|\le1$. Luego $\tilde\phi$ no tiene raíces en el disco cerrado si y solo si $\phi$ y $\Phi$ no las tienen. La invertibilidad es lo mismo con $\theta$ y $\Theta$. $\blacksquare$

∎

Por ejemplo, $1-\Theta z^{12}$ tiene doce raíces, todas a distancia $|\Theta|^{-1/12}$ del origen: queda invertible si $|\Theta|<1$, y con $\Theta=0{,}5567$ están a $1{,}05$, apenas fuera del círculo (figura anterior). Un $\Theta$ cercano a 1 casi no se distingue, numéricamente, de un $\Theta$ en el círculo.

**Multiplicar da más que sumar.** Compara dos modelos con los mismos dos parámetros, un regular $\theta$ y un estacional $\Theta$: el **multiplicativo** $(1-\theta B)(1-\Theta B^{12})=1-\theta B-\Theta B^{12}+\theta\Theta B^{13}$ y el **aditivo** $1-\theta B-\Theta B^{12}$. El primero tiene un término más, $\theta\Theta B^{13}$, que sale solo de multiplicar: la dependencia de «el mes anterior del año pasado», sin gastar un parámetro. En una serie mensual real esa dependencia suele existir, y por eso el multiplicativo es el modelo habitual.

*Diagrama: **El producto $(1-\theta B)(1-\Theta B^{12})$ en un cuadro de áreas.** Cada celda es el producto de un término de cada factor; la celda de abajo a la derecha, $\theta\Theta B^{13}$, es el término cruzado. A la derecha, los coeficientes con $\theta=0{,}4017$ y $\Theta=0{,}5567$ (el término del retardo 13 vale $0{,}2236$) y, debajo, el modelo aditivo, que no tiene nada en el 13.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-7))

> **Laboratorio interactivo: El SARIMA multiplicativo desarmado: expande $(1-\theta B)(1-\Theta B^{12})$ y mira los coeficientes que aparecen en los retardos 1, 12 y 13**
>
> Mueves $\theta$ y $\Theta$ y eliges entre cuatro modelos: media móvil o autorregresivo, multiplicativo o aditivo. Primero apuestas el coeficiente del retardo 13 del polinomio ya multiplicado y después lo revelas. Abajo ves la autocorrelación teórica que resulta. ¿Qué coeficiente aparece en el 13 en cada caso? ¿Qué retardos de la autocorrelación se llenan solo en el multiplicativo?
>
> Mueve las dos partes y apuesta qué coeficiente aparece en el retardo 13 del polinomio ya multiplicado; después pulsa «Revelar». En el aditivo no hay término cruzado: el retardo 13 vale 0. Abajo, qué hace cada versión con la autocorrelación en 11, 12 y 13.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-3

Un SARIMA se escribe, entonces, con dos triples. $(0,1,1)(0,1,1)_{12}$ quiere decir: una diferencia regular, una estacional, una media móvil regular y una estacional, con $s=12$. En software: `SARIMAX(x, order=(p,d,q), seasonal_order=(P,D,Q,s))` en `statsmodels.tsa.statespace.sarimax` (`SARIMAX` es el SARIMA con regresores exógenos, *seasonal ARIMA with exogenous regressors*; sin regresores es un SARIMA), `arima(x, order=c(p,d,q), seasonal=list(order=c(P,D,Q), period=s))` en R, y `auto.arima` (paquete `forecast`) o `auto_arima` (`pmdarima`) para buscar los órdenes. Los programas oficiales de desestacionalización, X-13ARIMA-SEATS del Census Bureau de Estados Unidos y **TRAMO-SEATS** (*Time series Regression with ARIMA noise, Missing values and Outliers* y *Signal Extraction in ARIMA Time Series*: regresión con ruido ARIMA, datos faltantes y atípicos, y extracción de señal en series ARIMA), usan un SARIMA de este tipo para extender la serie y limpiarla antes de descomponerla.

## El modelo de las líneas aéreas

> **Imagínalo así.** Entre todos los modelos estacionales, uno resuelve la mayoría de los casos con dos números: uno dice qué tanto pesa el pasado inmediato en el presente y otro qué tanto pesa el mismo mes del año pasado. El mejor ejemplo, el que le dio nombre al modelo, es el número de pasajeros de una aerolínea mes a mes.

**Box y Jenkins** (1970) ajustaron a los totales mensuales de pasajeros aéreos internacionales de 1949 a 1960 un SARIMA$(0,1,1)(0,1,1)_{12}$ sobre el **logaritmo** de la serie, y desde entonces se llama **modelo de las líneas aéreas** (*airline model*):

$$
\nabla\nabla_{12}\log x_t=(1-\theta B)(1-\Theta B^{12})Z_t,\qquad0<\theta,\Theta<1.\tag{8.7}
$$

El logaritmo es necesario porque la amplitud de la estación crece con el nivel: en los pasajeros, la diferencia entre el mes más alto y el más bajo del año es de $44$ mil en 1949 y de $232$ mil en 1960. Dos números describen todo: $\theta$ es la memoria de mes a mes, y $\Theta$ qué tan fija es la estación (sección 1). Se usa mucho porque es el modelo mínimo: una diferencia de cada tipo, una media móvil de cada tipo.

Para saber qué correlograma deja se llama $w_t=\nabla\nabla_{12}\log x_t$. Es una media móvil con **cuatro** pesos distintos de cero.

**Teorema 8.9** (la autocorrelación del modelo de las líneas aéreas). Sea $w_t=Z_t-\theta Z_{t-1}-\Theta Z_{t-12}+\theta\Theta Z_{t-13}$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Sus autocovarianzas son

$$
\begin{aligned}
\gamma(0)&=\sigma^2(1+\theta^2)(1+\Theta^2),\\
\gamma(1)&=-\theta\sigma^2(1+\Theta^2),\qquad\gamma(12)=-\Theta\sigma^2(1+\theta^2),\\
\gamma(11)&=\gamma(13)=\theta\Theta\sigma^2,
\end{aligned}\tag{8.8}
$$

y $\gamma(h)=0$ en los demás retardos $h\ge1$. Por tanto

$$
\rho(1)=\frac{-\theta}{1+\theta^2},\qquad\rho(12)=\frac{-\Theta}{1+\Theta^2},\qquad\rho(11)=\rho(13)=\rho(1)\,\rho(12).\tag{8.9}
$$

**Demostración · [Teorema 8.9](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-teo-aire).** Los pesos del proceso lineal son $\psi_0=1$, $\psi_1=-\theta$, $\psi_{12}=-\Theta$, $\psi_{13}=\theta\Theta$ y cero en las demás posiciones. Por la fórmula $\gamma(h)=\sigma^2\sum_j\psi_j\psi_{j+h}$ (cap. 4), solo cuentan los pares de posiciones no nulas a distancia $h$. Las distancias posibles entre las posiciones $\{0,1,12,13\}$ son: $1$ (pares $(0,1)$ y $(12,13)$), $11$ (par $(1,12)$), $12$ (pares $(0,12)$ y $(1,13)$), $13$ (par $(0,13)$) y $0$ (cada posición con ella misma). Entonces: - $h=0$: $\psi_0^2+\psi_1^2+\psi_{12}^2+\psi_{13}^2=1+\theta^2+\Theta^2+\theta^2\Theta^2=(1+\theta^2)(1+\Theta^2)$. - $h=1$: $\psi_0\psi_1+\psi_{12}\psi_{13}=-\theta-\theta\Theta^2=-\theta(1+\Theta^2)$. - $h=11$: $\psi_1\psi_{12}=\theta\Theta$. - $h=12$: $\psi_0\psi_{12}+\psi_1\psi_{13}=-\Theta-\theta^2\Theta=-\Theta(1+\theta^2)$. - $h=13$: $\psi_0\psi_{13}=\theta\Theta$.

Al dividir por $\gamma(0)$ se obtienen $\rho(1)=-\theta/(1+\theta^2)$ y $\rho(12)=-\Theta/(1+\Theta^2)$, y $\rho(11)=\rho(13)=\theta\Theta/[(1+\theta^2)(1+\Theta^2)]$, que es el producto de los dos: $\rho(1)\rho(12)=\frac{-\theta}{1+\theta^2}\cdot\frac{-\Theta}{1+\Theta^2}$. $\blacksquare$

∎

*Diagrama: **El cálculo de la autocovarianza, retardo por retardo.** Los cuatro pesos en las posiciones 0, 1, 12 y 13 y, para cada retardo $h$, los pares de posiciones a esa distancia, su suma de productos y la autocorrelación. En cualquier otro retardo no hay pares y la autocorrelación es cero.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-8))

Con los pasajeros ($\theta=0{,}4017$, $\Theta=0{,}5567$) salen $\rho(1)=-0{,}346$, $\rho(11)=\rho(13)=0{,}147$ y $\rho(12)=-0{,}425$, y $\gamma(0)=1{,}5213\,\sigma^2$. La autocorrelación **muestral** de $w_t$ con los 131 valores es $r_1=-0{,}341$, $r_{11}=0{,}064$, $r_{12}=-0{,}387$ y $r_{13}=0{,}152$. El valor de $r_{11}$ queda lejos del teórico, pero dentro de la banda $\pm1{,}96/\sqrt{131}=\pm0{,}171$ (cap. 1). De los otros 22 retardos hasta el 26, tres asoman apenas fuera de la banda (los retardos 3, 9 y 23, con $-0{,}202$, $0{,}176$ y $0{,}223$): con una banda del 95 % se espera cerca de uno por azar, y ninguno forma una estructura estacional.

*Diagrama: **Teórica contra muestral con los pasajeros.** Las barras verdes son $\rho(h)$ del modelo de las líneas aéreas con $\theta=0{,}4017$ y $\Theta=0{,}5567$ (solo en 1, 11, 12 y 13); los puntos son la autocorrelación muestral de $\nabla\nabla_{12}\log x_t$ con $n=131$. De los otros 22 retardos, tres (3, 9 y 23) asoman apenas fuera de la banda, cerca de lo esperado por azar y sin estructura.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-9))

> **Laboratorio interactivo: El modelo de las líneas aéreas: mueve $\Theta$ y $\theta$ y mira la autocorrelación con picos en 1, 11, 12 y 13**
>
> Mueves $\theta$ y $\Theta$ y ves a la vez una serie simulada con ese modelo (semilla 2026), la autocorrelación teórica en barras verdes con la muestral en puntos y la banda. Con la lista de arriba comparas con los pasajeros y con la demanda reales. ¿Qué pasa con los picos en 11 y 13 si $\Theta=0$? ¿Y si $\Theta$ se acerca a 1? ¿Se parece la demanda a los pasajeros?
>
> El modelo es ∇∇₁₂ log x_t = (1 − θB)(1 − ΘB¹²) Z_t. Arriba, la serie; abajo, la autocorrelación de su diferencia doble. Con la simulación, la teórica solo es distinta de cero en 1, 11, 12 y 13. Cambia a los pasajeros o a la demanda reales para ver qué tanto se parece a ellos.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-1

**Lo que dice cada parámetro.** El modelo $\nabla\log x_t=(1-\theta B)Z_t$ (sin la parte estacional) es el IMA(1,1) del cap. 7: sus predicciones son un suavizamiento exponencial con $\alpha=1-\theta$, y $\theta$ grande, cercano a 1, es un nivel muy estable. $\Theta$ juega el mismo papel en la estación: una media ponderada de los años anteriores para el perfil de cada mes. Si se deja de lado la parte regular, con $\Theta=0{,}5567$ el perfil de cada mes se actualiza con un peso de $0{,}44$ al último año y el resto con un decaimiento geométrico hacia atrás (los pesos de la forma invertida son $(1-\Theta)\Theta^{k}$).

**La huella en la demanda.** El correlograma de $\nabla\nabla_{12}\log y_t$ de la demanda tiene $r_1=-0{,}317$, $r_{11}=0{,}161$, $r_{12}=-0{,}451$ y $r_{13}=0{,}163$, con banda $\pm0{,}130$. Si el modelo de las líneas aéreas fuera exacto, $r_{11}$ y $r_{13}$ serían aproximadamente $r_1\,r_{12}=0{,}143$: valen $0{,}161$ y $0{,}163$. Es el mismo dibujo de los pasajeros, y el cap. 9 propondrá este modelo para la demanda, el cap. 10 lo estimará y el 11 lo diagnosticará y pronosticará.

### Práctica (en la terminal): Ajusta un SARIMA(0,1,1)(0,1,1)₁₂ a la serie clásica de pasajeros con `statsmodels.tsa.statespace.SARIMAX` y con `arima` en R, y compara

Vas a estimar $\theta$ y $\Theta$ de los pasajeros en Python y en R, a comparar la autocorrelación teórica del modelo con la muestral de la diferencia doble y a mirar los residuos con y sin la media móvil estacional. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así y baja los datos:

```
# Windows
mkdir $HOME\series
cd $HOME\series
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib statsmodels
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
mkdir -p ~/series
cd ~/series
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib statsmodels
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

Si ya la tienes, solo entra en la carpeta con el entorno activado:

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. En Python. Guarda este programa como `sarima_pasajeros.py` en la carpeta.

```
"""SARIMA(0,1,1)(0,1,1)12 sobre los pasajeros aéreos: estimación, autocorrelación teórica contra muestral y residuos.
Uso: python sarima_pasajeros.py   (en la carpeta series, con el entorno activado; escribe sarima_pasajeros.png)"""
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.statespace.sarimax import SARIMAX
from statsmodels.tsa.stattools import acf

from series import pasajeros

lp = np.log(pasajeros())                      # el logaritmo estabiliza la amplitud de la estación
w = lp.diff().diff(12).dropna()               # w = ∇∇12 log x, 131 valores
print("n de w:", len(w), " r1, r11, r12, r13 muestrales:", np.round(acf(w, nlags=13)[[1, 11, 12, 13]], 3))

modelo = SARIMAX(lp, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)).fit(disp=False)
th, Th = float(-modelo.params["ma.L1"]), float(-modelo.params["ma.S.L12"])   # statsmodels escribe 1 + θ_1 B; el curso, 1 − θ B
print(f"\nθ = {th:.4f}  Θ = {Th:.4f}  σ² = {modelo.params['sigma2']:.6f}  AIC = {modelo.aic:.2f}")

# autocorrelación teórica de (1 − θB)(1 − ΘB¹²)Z: solo 1, 11, 12 y 13
rho = {1: -th / (1 + th**2), 12: -Th / (1 + Th**2)}
rho[11] = rho[13] = rho[1] * rho[12]
print("teórica   r1, r11, r12, r13:", [round(rho[h], 3) for h in (1, 11, 12, 13)])

res = modelo.resid.iloc[13:]                  # se descartan los 13 primeros, que dependen de los valores iniciales
lb = acorr_ljungbox(res, lags=[12], model_df=2)   # Ljung-Box: contrasta si los residuos son ruido blanco
print(f"\nresiduos: r12 = {acf(res, nlags=12)[12]:.3f}  Ljung-Box Q(12) = {lb.lb_stat.iloc[0]:.2f}  p = {lb.lb_pvalue.iloc[0]:.3f}")

# el mismo modelo sin la parte estacional de la media móvil: (0,1,1)(0,1,0)12
sin = SARIMAX(lp, order=(0, 1, 1), seasonal_order=(0, 1, 0, 12)).fit(disp=False)
res2 = sin.resid.iloc[13:]
print(f"sin MA estacional: r12 de los residuos = {acf(res2, nlags=12)[12]:.3f}  AIC = {sin.aic:.2f}")

banda = 1.96 / np.sqrt(len(w))
fig, ejes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)
H = 26
r_w = acf(w, nlags=H)
ejes[0].bar([1, 11, 12, 13], [rho[h] for h in (1, 11, 12, 13)], width=0.5, color="tab:green", label="teórica del modelo")
ejes[0].plot(range(1, H + 1), r_w[1:], "o", color="tab:purple", label="muestral de w")
ejes[0].set_title("∇∇12 log pasajeros")
ejes[0].legend()
for ax, r, titulo in [(ejes[1], acf(res, nlags=H), "residuos del modelo completo"), (ejes[2], acf(res2, nlags=H), "residuos sin MA estacional")]:
    ax.plot(range(1, H + 1), r[1:], "o", color="tab:purple")
    ax.set_title(titulo)
for ax in ejes:
    ax.axhline(0, color="gray", lw=0.8)
    ax.axhline(banda, color="gray", ls="--")
    ax.axhline(-banda, color="gray", ls="--")
    ax.set_xlabel("retardo")
plt.tight_layout()
plt.savefig("sarima_pasajeros.png", dpi=120)
plt.show()
```

```
python sarima_pasajeros.py
```

2. En R. Guarda este guion como `sarima_pasajeros.R` y córrelo con R instalado, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador: solo usa `stats` y la serie `AirPassengers`, que vienen con R.

```
# SARIMA(0,1,1)(0,1,1)12 sobre los pasajeros: stats::arima, residuos y autocorrelación
x <- log(AirPassengers)                       # la serie clásica de Box y Jenkins, viene con R
m <- arima(x, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12))
print(m)                                      # ma1 y sma1 con el signo de R: 1 + θ1 B
cat("\nθ =", round(-coef(m)["ma1"], 4), " Θ =", round(-coef(m)["sma1"], 4), " sigma^2 =", round(m$sigma2, 6), " AIC =", round(AIC(m), 2), "\n")
r <- residuals(m)[-(1:13)]                    # se descartan los 13 primeros
print(Box.test(r, lag = 12, type = "Ljung-Box", fitdf = 2))
cat("r12 de los residuos:", round(acf(r, plot = FALSE, lag.max = 12)$acf[13], 3), "\n")
m0 <- arima(x, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 0), period = 12))
r0 <- residuals(m0)[-(1:13)]
cat("sin MA estacional: r12 de los residuos =", round(acf(r0, plot = FALSE, lag.max = 12)$acf[13], 3), " AIC =", round(AIC(m0), 2), "\n")
png("sarima_pasajeros_R.png", 900, 400)
par(mfrow = c(1, 2))
acf(diff(diff(x), 12), lag.max = 26, main = "acf de la diferencia doble")
acf(r, lag.max = 26, main = "acf de los residuos")
dev.off()
```

```
Rscript sarima_pasajeros.R
```

**Qué observar:** que las estimaciones coinciden: Python da $\theta=0{,}4017$, $\Theta=0{,}5567$, $\sigma^2=0{,}001348$ y AIC (*Akaike information criterion*, criterio de información de Akaike, cap. 10) $-483{,}39$, y R da $0{,}4018$, $0{,}5569$, $0{,}001348$ y $-483{,}4$ (la diferencia es del optimizador; el script cambia el signo de `ma.L1` y `ma1` al del curso); que los errores estándar **no** coinciden (`statsmodels` da $0{,}073$ y $0{,}096$ y R $0{,}090$ y $0{,}073$: aproximan la matriz de información de otra manera); que la autocorrelación teórica es $-0{,}346$; $0{,}147$; $-0{,}425$; $0{,}147$ y la muestral $-0{,}341$; $0{,}064$; $-0{,}387$; $0{,}152$, y que los residuos del modelo completo ya no tienen el pico del retardo 12 (Python $r_{12}=-0{,}053$ y R $-0{,}043$; prueba de Ljung-Box, *Ljung-Box test*, que contrasta si los residuos son ruido blanco y se estudia en el [cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html): $Q(12)=8{,}47$ con $p=0{,}583$ en Python y $8{,}60$ con $p=0{,}570$ en R), mientras que **sin la media móvil estacional** el residuo conserva $r_{12}=-0{,}414$ y el AIC sube a $-449{,}98$.

> **En la práctica.** **Dónde vive el SARIMA.** Es una línea base habitual del pronóstico de demanda de corto plazo, en electricidad, en tráfico de telecomunicaciones, en ventas o en llamadas de un centro de contacto: el modelo contra el cual se mide uno más elaborado. En R lo ajustan `forecast` (`Arima`, `auto.arima`) y `fable`; en Python, `statsmodels` (`SARIMAX`, en la forma de espacio de estados del cap. 10) y `pmdarima` (`auto_arima`). Los institutos de estadística desestacionalizan series oficiales con X-13ARIMA-SEATS, que ajusta un SARIMA con atípicos antes de descomponer. Cuando hay más de una estación (por ejemplo, ciclo diario y semanal en el tráfico de una red) el SARIMA de un solo $s$ no alcanza y se usan modelos con regresores de Fourier, **TBATS** (*Trigonometric, Box-Cox, ARMA errors, Trend and Seasonal components*: componentes trigonométricas, transformación de Box-Cox, errores ARMA, tendencia y estación) o Prophet, que quedan fuera de este curso. Dos precauciones: no diferenciar de más ([Proposición 8.2](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-det) muestra el precio) y mirar el correlograma de los residuos ([cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html)).

## Ejercicios

**Ejercicio 8.1** ★☆☆. En el modelo de las líneas aéreas con $\theta=0{,}5$ y $\Theta=0{,}8$, calcula $\rho(1)$, $\rho(11)$, $\rho(12)$ y $\rho(13)$ y verifica que $\rho(11)=\rho(1)\rho(12)$.

**Pista.** Usa $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\theta\Theta/[(1+\theta^2)(1+\Theta^2)]$.

**Solución.** $\rho(1)=-0{,}5/1{,}25=-0{,}4$; $\rho(12)=-0{,}8/1{,}64=-0{,}4878$; $\rho(11)=\rho(13)=0{,}4/(1{,}25\cdot1{,}64)=0{,}1951$. El producto $(-0{,}4)(-0{,}4878)=0{,}1951$: coincide.

**Ejercicio 8.2** ★☆☆. Un AR estacional de periodo 12 tiene $\Phi=-0{,}6$. Da $\rho(12)$, $\rho(24)$, $\rho(36)$ y $\phi_{12,12}$, y di qué retardos de la autocorrelación y de la parcial valen cero.

**Pista.** Usa la ecuación [(8.4)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-sar) y que la parcial de un AR estacional vale $\Phi$ en el retardo 12.

**Solución.** $\rho(12)=-0{,}6$, $\rho(24)=0{,}36$, $\rho(36)=-0{,}216$ (el signo alterna) y $\phi_{12,12}=-0{,}6$. La autocorrelación vale cero en todos los retardos que no son múltiplos de 12, y la parcial vale cero en todos salvo en el 12.

**Ejercicio 8.3** ★☆☆. Expande $(1-0{,}5B)(1-0{,}8B^{12})$ y compáralo con $1-0{,}5B-0{,}8B^{12}$. ¿En qué retardo difieren y cuánto vale el coeficiente que sobra?

**Pista.** Multiplica término por término, como en el cuadro de áreas.

**Solución.** $(1-0{,}5B)(1-0{,}8B^{12})=1-0{,}5B-0{,}8B^{12}+0{,}4B^{13}$. Difieren solo en el retardo 13, donde el multiplicativo tiene $+0{,}4=\theta\Theta$ y el aditivo tiene 0.

**Ejercicio 8.4** ★★☆. Demuestra que $\nabla\nabla_{12}$ anula $x_t=a+bt+s_t$ con $s_{t+12}=s_t$, y que $\nabla_{12}$ deja la constante $12\,b$. ¿Qué es $12\,b$ si $x_t=\log y_t$?

**Pista.** Calcula primero $\nabla_{12}x_t$, que no tiene $s_t$, y después aplica $\nabla$ a una constante.

**Solución.** $\nabla_{12}x_t=b\,t-b(t-12)+s_t-s_{t-12}=12\,b$, constante. $\nabla(12b)=12b-12b=0$. Si $x_t=\log y_t$, $12\,b$ es el crecimiento anual continuo del logaritmo; con la demanda, la media de $\nabla_{12}\log y_t$ es $0{,}0316$ (unos $3{,}2\,\%$ al año).

**Ejercicio 8.5** ★★☆. Con `series.py`, calcula $\nabla\nabla_{12}\log y_t$ de la demanda y su autocorrelación en los retardos 1, 11, 12 y 13. Compara $r_{11}$ y $r_{13}$ con el producto $r_1r_{12}$ y di si el modelo de las líneas aéreas es razonable.

**Pista**

`w = np.log(demanda()).diff().diff(12).dropna()` y `acf(w, nlags=13)` de `statsmodels.tsa.stattools`.

**Solución.** $r_1=-0{,}317$, $r_{11}=0{,}161$, $r_{12}=-0{,}451$, $r_{13}=0{,}163$ con $n=227$ y banda $\pm0{,}130$. El producto $r_1r_{12}=0{,}143$ es cercano a $r_{11}$ y $r_{13}$ (diferencias de $0{,}02$, dentro del error de muestreo), así que la estructura de las líneas aéreas es razonable para proponerla; los demás retardos hasta el 13 tienen poca estructura, aunque tres superan la banda $\pm0{,}130$ ($r_5=-0{,}192$, $r_7=0{,}148$ y $r_{10}=0{,}153$), sin formar el patrón estacional.

**Ejercicio 8.6** ★★★. Demuestra [Proposición 8.3](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-sto): si $X_t=S_t+Z_t$ y $S_t=S_{t-s}+\omega_t$, la diferencia estacional tiene $\rho_W(s)=-1/(2+r)$ con $r=\sigma_\omega^2/\sigma^2$, y deduce que $\Theta=\bigl(2+r-\sqrt{r^2+4r}\bigr)/2$.

**Pista.** Para $\Theta$, resuelve $\Theta^2-(2+r)\Theta+1=0$ y toma la raíz menor que 1.

**Solución.** La primera parte está en la demostración de la proposición. De $(1+\Theta^2)/\Theta=r+2$ sale $\Theta^2-(r+2)\Theta+1=0$, de raíces $\Theta=\bigl[(r+2)\pm\sqrt{(r+2)^2-4}\bigr]/2$ y $(r+2)^2-4=r^2+4r$. El producto de las raíces es 1: la menor es la invertible, $\Theta=\bigl(2+r-\sqrt{r^2+4r}\bigr)/2$. Con $r=1$ da $(3-\sqrt5)/2=0{,}382$; con $r=0$, $\Theta=1$.

**Ejercicio 8.7** ★★★. Demuestra que $(1-\phi B)(1-\Phi B^{s})X_t=Z_t$ es causal si y solo si $|\phi|<1$ y $|\Phi|<1$, y que su polinomio de retardos tiene el término $\phi\Phi B^{s+1}$. ¿Se puede decir lo mismo del modelo aditivo $1-\phi B-\Phi B^s$?

**Pista.** Para el aditivo, prueba $\phi=0{,}6$ y $\Phi=0{,}6$ con $s=12$ y mira el módulo de una raíz real de $1-0{,}6z-0{,}6z^{12}$ en $(0,1)$.

**Solución.** Es un caso particular de [Proposición 8.8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-causal) con $\phi(z)=1-\phi z$ y $\Phi(z)=1-\Phi z$, cuyas raíces son $1/\phi$ y $1/\Phi$: fuera del círculo si y solo si $|\phi|<1$ y $|\Phi|<1$. El producto $(1-\phi B)(1-\Phi B^s)=1-\phi B-\Phi B^s+\phi\Phi B^{s+1}$. Para el aditivo la condición no es esa: $g(z)=1-0{,}6z-0{,}6z^{12}$ vale $1$ en $z=0$ y $-0{,}2$ en $z=1$, así que se anula en algún $z\in(0,1)$ y el proceso no es causal aunque cada coeficiente sea menor que 1 (la suma $|\phi|+|\Phi|$ sí debe ser menor que 1 para garantizarlo).

**Ejercicio 8.8** ★★★. Con los pasajeros (`pasajeros()` de `series.py`), calcula la desviación típica de $\log x_t$, $\nabla_{12}\log x_t$, $\nabla\nabla_{12}\log x_t$ y $\nabla\log x_t$. ¿Cuántas diferencias y de qué tipo quita cada una? ¿Qué te dice el valor de $\nabla_{12}$ promedio?

**Pista.** Con una serie `lp` de pandas: `lp.std()`, `lp.diff(12).std()`, `lp.diff().diff(12).std()` y `lp.diff().std()`; la media de `lp.diff(12)` es el crecimiento anual.

**Solución.** $0{,}4415$; $0{,}0616$; $0{,}0458$; $0{,}1066$. Solo $\nabla$ (sin $\nabla_{12}$) deja la estación y su desviación típica es alta; $\nabla_{12}$ baja mucho; la segunda diferencia baja aún más ($0{,}0616\to0{,}0458$), señal de que la tendencia no es lineal y hace falta $d=1$ además de $D=1$. La media de $\nabla_{12}\log x_t$ es $0{,}1198$: un crecimiento de unos $12{,}7\,\%$ al año.

## Con la IA

### Prompt para la IA: Revisa mi serie estacional

```
Te paso una serie mensual (la pego abajo) y la desviación típica de la serie, de su diferencia estacional y de sus dos diferencias, más los valores de la autocorrelación en los retardos 1, 11, 12 y 13 de la serie diferenciada. Dime, en orden: si una diferencia estacional es suficiente o hace falta además la regular (y con qué argumento numérico); si el patrón de picos en 1, 11, 12 y 13 corresponde al modelo de las líneas aéreas o a otro modelo; qué $\theta$ y $\Theta$ aproximados darían esas autocorrelaciones (con $\rho(1)=-\theta/(1+\theta^2)$ y $\rho(12)=-\Theta/(1+\Theta^2)$); y si un $\Theta$ cercano a 1 sugiere que estoy sobrediferenciando una estación fija.
```

## La idea clave

La estacionalidad es dependencia a distancia $s$. Si la estación es un patrón fijo, la diferencia estacional la sobrediferencia y deja una media móvil estacional con $\Theta=1$, sobre el círculo; si el patrón se va corriendo, deja un $\Theta<1$, y de $\rho_W(12)=-1/(2+r)$ se lee cuánto se corre. Los procesos estacionales puros son los AR y MA de siempre con $B^{s}$ en lugar de $B$: el AR estacional tiene picos que decaen como $\Phi^k$ en 12, 24 y 36 y una parcial que se corta en 12. El modelo multiplicativo $\phi(B)\Phi(B^s)\nabla^d\nabla_s^DX_t=\theta(B)\Theta(B^s)Z_t$ multiplica polinomios, y el producto trae un término cruzado gratis. El modelo de las líneas aéreas tiene cuatro pesos distintos de cero y una autocorrelación calculada completa: $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\rho(13)=\rho(1)\rho(12)$; con los pasajeros, $\hat\theta=0{,}4017$ y $\hat\Theta=0{,}5567$, y la demanda deja el mismo dibujo.

*La estacionalidad es dependencia a distancia $s$, y se modela con los mismos polinomios evaluados en $B^s$.*

## Pruébate

### Pruébate

- **¿Qué le pasa a una estación determinística cuando se le aplica la diferencia estacional?**
  Respuesta: Queda $\nabla_sX_t=Z_t-Z_{t-s}$: una media móvil estacional con $\Theta=1$, con raíz sobre el círculo unidad (no invertible), y autocorrelación $-1/2$ en el retardo $s$.
- **¿Qué dice el valor de $\Theta$ sobre la estación?**
  Respuesta: Qué tan fija es: cerca de 1, casi fija (y la diferencia estacional casi la sobrediferencia); cerca de 0, la estación se mueve mucho. Con $r$ la varianza de la deriva relativa a la del ruido, $r=(1-\Theta)^2/\Theta$.
- **¿Cómo es la autocorrelación y la parcial de $X_t=\Phi X_{t-12}+Z_t$?**
  Respuesta: La autocorrelación vale $\Phi^k$ en el retardo $12k$ y cero en los demás; la parcial vale $\Phi$ en el 12 y cero en todos los demás retardos.
- **¿Qué gana el modelo multiplicativo sobre el aditivo con los mismos parámetros?**
  Respuesta: El término cruzado $\theta\Theta B^{13}$ (la dependencia con el mes anterior del año pasado) sin parámetro nuevo; en la autocorrelación, los picos en 11 y 13.
- **¿En qué retardos es distinta de cero la autocorrelación del modelo de las líneas aéreas y cuánto vale en cada uno?**
  Respuesta: En 1, 11, 12 y 13: $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\rho(13)=\rho(1)\rho(12)$; con $0{,}4017$ y $0{,}5567$, $-0{,}346$; $0{,}147$; $-0{,}425$; $0{,}147$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué son las pruebas de raíces unitarias estacionales de Hylleberg, Engle, Granger y Yoo y qué raíces contrasta cada una?
   Pista: busca «seasonal unit root test Hylleberg Engle Granger Yoo».
2. ¿Qué es un modelo regARIMA (regresión con errores ARIMA)?
   Pista: busca «regARIMA model regression ARIMA errors X-13ARIMA-SEATS».
3. ¿Cómo funcionan los regresores de Fourier o TBATS con dos estaciones o con un periodo no entero, como las 52,18 semanas de un año?
   Pista: busca «multiple seasonality Fourier terms TBATS forecasting».
4. ¿Qué es un modelo de estacionalidad con parámetros que cambian de año en año en espacio de estados?
   Pista: busca «structural time series model basic structural model seasonal component Harvey».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · Hyndman y Athanasopoulos, el libro libre en línea; el repositorio tiene su fuente y el enlace a la versión web, con el SARIMA y ejemplos en R, en inglés
- [SARIMAX en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.tsa.statespace.sarimax.SARIMAX.html) · la clase de la práctica, con seasonal_order
- [arima en R (stats)](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/arima.html) · el ajuste de la práctica con seasonal = list(order, period)
- [AirPassengers](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/AirPassengers.html) · la serie clásica de pasajeros y su origen, en inglés
- [Autoregressive integrated moving average](https://en.wikipedia.org/wiki/Autoregressive_integrated_moving_average) · el ARIMA y su versión estacional, en inglés
- [Box–Jenkins method](https://en.wikipedia.org/wiki/Box%E2%80%93Jenkins_method) · la metodología del ciclo completo, en inglés
- [X-13ARIMA-SEATS](https://www.census.gov/data/software/x13as.html) · el programa del Census Bureau para desestacionalizar con un modelo SARIMA

---

# Identificación del modelo

*Antes de ajustar un modelo hay que decidir tres cosas: si se transforma la serie, cuántas veces se diferencia y qué órdenes tiene lo que queda. Con la demanda de electricidad, la amplitud de la estación se duplica en GWh entre 2005 y 2024 (548 contra 1 099) y con el logaritmo pasa de 0,147 a 0,163; las pruebas de raíz unitaria dicen que el logaritmo necesita diferencias, y los correlogramas de $\nabla\nabla_{12}\log y_t$, con $r_1=-0{,}317$ y $r_{12}=-0{,}451$, proponen el modelo de las líneas aéreas. El capítulo demuestra el límite logarítmico de Box-Cox, deduce la distribución de Dickey-Fuller y explica por qué la t de Student no sirve: con ella se rechazaría una raíz unitaria verdadera el 46 % de las veces.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html.

El material de Matemática está en proceso de curado: puede tener errores.

Los capítulos anteriores dieron las piezas: los procesos autorregresivos (AR), de medias móviles (MA) y mixtos (ARMA) ([caps. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) y [5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html)), los integrados ([cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html)) y los estacionales ([cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html)). Falta el paso que los une con los datos. **Identificar** (*model identification*) es proponer, mirando la serie, una transformación, un orden de diferenciación y los órdenes $p$, $q$, $P$, $Q$ del modelo. Es la primera etapa del ciclo de Box y Jenkins; las otras tres (estimar, diagnosticar y pronosticar) son de los [caps. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) y [11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html). Aquí se **propone** el modelo final de la demanda; no se estima.

> **Imagínalo así.** Un médico no receta antes de examinar. Primero ve al paciente (graficar), después pide los análisis de rutina (pruebas de raíz unitaria) y por último interpreta las radiografías (los correlogramas). Ninguna prueba es infalible: un buen médico las cruza. Identificar es ese examen, y su resultado es una hipótesis que la estimación y el diagnóstico pondrán a prueba.

*Diagrama: **Del dato al modelo propuesto.** Cinco pasos y, debajo de cada uno, lo que sale con la demanda de 2005 a 2024 (240 meses: la identificación es exploratoria y mira también 2024): se grafica, se estabiliza la varianza (Box-Cox, λ = 0), se estabiliza la media (las pruebas de raíz unitaria ADF y KPSS, que se definen en la sección 3, y las diferencias ∇ y ∇₁₂), se leen los correlogramas de la serie resultante y se propone el SARIMA(0,1,1)(0,1,1)₁₂ sobre el logaritmo. La flecha de vuelta indica que un diagnóstico malo obliga a identificar otra vez.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-1))

## La transformación que estabiliza la varianza: Box-Cox

En la demanda, la estación crece con el nivel: entre el mes más bajo y el más alto del año hay 548 GWh en 2005 y 1 099 en 2024. Un modelo ARMA supone que el ruido tiene la misma varianza en toda la serie, y aquí la variación de cada año es un porcentaje del nivel. La solución es **transformar** la serie antes de modelarla. La familia más usada es la de Box y Cox.

**Definición 9.1** (transformación de Box-Cox). Sea $y>0$. La **transformación de Box-Cox** (*Box-Cox transformation*) de parámetro $\lambda\in\mathbb R$ es

$$
y^{(\lambda)}=\begin{cases}\dfrac{y^{\lambda}-1}{\lambda}, & \lambda\ne0,\\[2mm] \log y, & \lambda=0.\end{cases}\tag{9.1}
$$

Con $\lambda=1$ es la serie original (desplazada), con $\lambda=\tfrac12$ una raíz cuadrada, con $\lambda=-1$ un inverso, y $\lambda=0$ el logaritmo.

La definición con $\lambda=0$ aparte parece arbitraria, pero no lo es: es el límite de las demás.

**Proposición 9.2** (el logaritmo es el límite de Box-Cox). Para todo $y>0$, $\displaystyle\lim_{\lambda\to0}\frac{y^{\lambda}-1}{\lambda}=\log y$.

**Demostración · [Proposición 9.2](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-limite).** Sea $a=\log y$ y $f(\lambda)=y^{\lambda}=e^{\lambda a}$. Entonces $(y^{\lambda}-1)/\lambda=(f(\lambda)-f(0))/(\lambda-0)$ es el cociente incremental de $f$ en $0$, que tiende a $f'(0)$. Como $f'(\lambda)=a\,e^{\lambda a}$, $f'(0)=a=\log y$. $\blacksquare$

∎

Así la familia es continua en $\lambda$, como en el laboratorio de abajo. ¿Qué $\lambda$ estabiliza la varianza? La respuesta sale del **método delta** (*delta method*): si $Y$ tiene media $\mu$ y una varianza pequeña, $\operatorname{Var}g(Y)\approx g'(\mu)^2\operatorname{Var}Y$, la aproximación de primer orden de una función suave.

**Proposición 9.3** (qué λ estabiliza la varianza). Si la desviación típica de $Y_t$ es proporcional a una potencia de su media, $\operatorname{sd}(Y_t)=c\,\mu_t^{\,1-\lambda}$, entonces $\operatorname{Var}\bigl(Y_t^{(\lambda)}\bigr)\approx c^2$ no depende de $t$ (a primer orden).

**Demostración · [Proposición 9.3](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-delta).** Con $g(y)=(y^{\lambda}-1)/\lambda$ se tiene $g'(y)=y^{\lambda-1}$, también para $\lambda=0$ ($g=\log$, $g'=1/y$). Por el método delta, $\operatorname{Var}g(Y_t)\approx\mu_t^{2\lambda-2}\cdot c^2\mu_t^{2-2\lambda}=c^2$. $\blacksquare$

∎

Dos casos fijan las ideas. Si la desviación es proporcional a la media ($1-\lambda=1$, $\lambda=0$), se toma el logaritmo: una estación que es un porcentaje del nivel. Si la varianza es proporcional a la media, como en un conteo de Poisson, $\operatorname{sd}\propto\mu^{1/2}$, $\lambda=\tfrac12$, la raíz cuadrada.

> **Laboratorio interactivo: Box-Cox sobre la demanda: mueve λ y mira cómo la amplitud estacional deja de crecer con el nivel**
>
> Mueves $\lambda$ de $-1$ a $1{,}5$ sobre la demanda mensual de 2005 a 2024 y ves la serie transformada, la amplitud de la estación de cada año (relativa a su media) y los dos criterios de elección: el de Guerrero y la verosimilitud perfil (*profile likelihood*). Antes de revelar, apuesta cuánto vale el cociente de amplitudes 2024 / 2005 con el logaritmo. ¿Con qué $\lambda$ queda parejo el gráfico de barras? ¿Cae el logaritmo dentro del intervalo del 95 %? ¿Qué pasa con $\lambda<0$?
>
> La transformación es (y^λ − 1)/λ, y el logaritmo cuando λ = 0. Cada año aporta una media y una desviación típica de sus 12 meses; Guerrero busca el λ que hace constante el cociente desviación / media^1−λ. La verosimilitud perfil es la de scipy.stats.boxcox sobre los 240 meses; el intervalo del 95 % es donde cae menos de 1,92 bajo el máximo. Datos: demanda 2005–2024.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-lab-3

¿Cómo se elige $\lambda$ con datos? Hay dos recetas.

**Guerrero** (*Guerrero's method*). La proposición [Proposición 9.3](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-delta) da el criterio. Se parte la serie en grupos de la longitud de la estación (aquí los 20 años, de 12 meses), se calcula la media $m_i$ y la desviación típica $s_i$ de cada grupo y se elige el $\lambda$ que hace más constante el cociente $s_i/m_i^{\,1-\lambda}$, medido por su coeficiente de variación (la desviación entre la media de esos 20 cocientes). Con la demanda sale $\lambda=0{,}06$.

**Máxima verosimilitud** (*maximum likelihood*). Se supone que $Y_t^{(\lambda)}$ es normal con media y varianza constantes y se maximiza la log-verosimilitud perfil (*profile likelihood*), que (salvo constantes) vale

$$
\ell(\lambda)=-\frac n2\log\hat\sigma^2_\lambda+(\lambda-1)\sum_{t=1}^n\log y_t,\tag{9.2}
$$

donde $\hat\sigma^2_\lambda$ es la varianza muestral de los $y_t^{(\lambda)}$ y el segundo término es el jacobiano de la transformación. Es lo que calcula `scipy.stats.boxcox`. Con la demanda sale $\lambda=-0{,}149$, con un intervalo del 95 % (donde $\ell$ cae menos de $1{,}92$ bajo su máximo) de $-0{,}85$ a $0{,}55$.

*Diagrama: **Cuatro transformaciones de la demanda.** La serie de 2005 a 2024 con $\lambda=1$ (GWh), $0{,}5$, $0$ (logaritmo) y $-1$ (inverso), con la amplitud de la estación de 2005 y la de 2024 marcadas en cada panel. El cociente 2024 / 2005 es $2{,}01$ en GWh, $1{,}49$ con la raíz cuadrada, $1{,}10$ con el logaritmo y $0{,}61$ con el inverso, que sobrecorrige.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-2))

*Diagrama: **Los dos criterios para elegir λ.** A la izquierda, el criterio de Guerrero (menor es mejor): mínimo en $0{,}06$; el logaritmo da $0{,}0856$ contra $0{,}0849$ del mínimo y la serie sin transformar, $0{,}192$. A la derecha, la verosimilitud perfil: máximo en $-0{,}149$, con el intervalo del 95 % sombreado, que contiene al cero.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-3))

Los dos criterios apuntan a un $\lambda$ cercano a cero: la verosimilitud en $\lambda=0$ está $0{,}09$ unidades bajo el máximo. Se elige $\lambda=0$ porque el efecto de un mes se lee como porcentaje y la diferencia del logaritmo es el crecimiento mensual. Los pasajeros del [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html) dan lo mismo: $\lambda=0{,}148$ por verosimilitud, con un intervalo del 95 % de $-0{,}24$ a $0{,}53$ que contiene al cero (Guerrero da $-0{,}29$).

La transformación exige $y>0$, y al volver a la escala original el exponencial del pronóstico del logaritmo es la mediana, no la media ([cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html)).

## La transformación que estabiliza la media: el orden de diferenciación regular y estacional

Con la varianza estable (el logaritmo), falta quitar lo que mueve la **media**: la tendencia y la estación. El [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html) mostró que $\nabla=1-B$ elimina una tendencia (un polinomio de grado $k$ necesita $k$ diferencias) y $\nabla_{12}=1-B^{12}$ una estación fija; el [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) y el [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html) los pusieron dentro del modelo como $d$ y $D$. La pregunta práctica es **cuántas** veces. Se toma la que sea justa: de menos deja raíz unitaria, de más agrega una raíz unitaria al MA (síntomas en el [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html)).

Tres señales guían la decisión. El gráfico y el correlograma: una serie que no vuelve a su media y cuya autocorrelación decae lento (con el logaritmo de la demanda, $r_1=0{,}973$, $r_{12}=0{,}869$, $r_{24}=0{,}740$) necesita diferencias; picos en los múltiplos de $12$ que no decaen piden $\nabla_{12}$. La **varianza** de la serie diferenciada: cada diferencia justa la baja y una de más la sube (regla de Box y Jenkins). Y las pruebas de la siguiente sección. En la práctica $D\le1$ y $d+D\le2$ casi siempre.

| diferencias | serie | varianza | $r_1$ |
|---|---|---|---|
| ninguna | $\log y_t$ | $0{,}04093$ | $0{,}973$ |
| $d=1$ | $\nabla\log y_t$ | $0{,}00147$ | $0{,}533$ |
| $D=1$ | $\nabla_{12}\log y_t$ | $0{,}000398$ | $0{,}519$ |
| $d=1$, $D=1$ | $\nabla\nabla_{12}\log y_t$ | $0{,}000381$ | $-0{,}317$ |
| $d=2$ | $\nabla^2\log y_t$ | $0{,}00138$ | $0{,}018$ |
| $D=2$ | $\nabla_{12}^2\log y_t$ | $0{,}00105$ | $0{,}457$ |
| $d=2$, $D=1$ | $\nabla^2\nabla_{12}\log y_t$ | $0{,}00101$ | $-0{,}577$ |

La varianza baja más de cien veces con $d=D=1$, el mínimo de la tabla, y sube a $0{,}00101$ al agregar una diferencia más, con $r_1=-0{,}577$, más allá del $-0{,}5$ que delata la sobrediferenciación. La mejora de $D=1$ a $d=D=1$ es chica (un 4 %): $\nabla_{12}$ ya hace casi todo y la regular quita una tendencia que se mueve. Lo que decide es que $\nabla_{12}\log y_t$ conserva una autocorrelación que decae lento ($0{,}519$; $0{,}345$; $0{,}277$; $0{,}272$) y que, con $\nabla\nabla_{12}$, el $r_1$ queda lejos de $-0{,}5$.

*Diagrama: **Cada diferencia quita una forma de no estacionariedad.** El logaritmo de la demanda (varianza $0{,}0409$), su primera diferencia (sin tendencia, pero con la estación: $0{,}00147$), la diferencia estacional ($0{,}000398$, todavía con $r_1=0{,}52$) y la doble diferencia $w_t=\nabla\nabla_{12}\log y_t$ ($0{,}000381$, $r_1=-0{,}32$). Abril a junio de 2020 queda sombreado: el choque asoma en los cuatro paneles.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-4))

La doble diferencia cuesta 13 meses de datos: la serie $w_t$ tiene $227$ valores, de febrero de 2006 a diciembre de 2024.

## Contrastes de raíces unitarias: Dickey-Fuller y Dickey-Fuller aumentado

Las señales visuales se confirman con una **prueba de raíz unitaria** (*unit root test*). La de **Dickey-Fuller** (DF, por David Dickey y Wayne Fuller) parte del AR(1) $X_t=\rho X_{t-1}+Z_t$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$ y contrasta

$$
H_0:\rho=1\ \text{(raíz unitaria)}\qquad\text{contra}\qquad H_1:\rho<1\ \text{(estacionario)}.
$$

Restando $X_{t-1}$ se obtiene $\nabla X_t=\gamma X_{t-1}+Z_t$ con $\gamma=\rho-1$: se regresa la diferencia sobre el nivel anterior y se mira el estadístico $\tau=\hat\gamma/\operatorname{e.e.}(\hat\gamma)$ (la «t» de $\gamma$), que será muy negativo si hay estacionariedad. A la regresión se le agrega una **constante**, o una constante y una **tendencia** lineal, según cómo se vea la serie. La distribución de $\tau$ **no** es la de una t (siguiente sección): sus valores críticos están tabulados (MacKinnon).

Si $Z_t$ no es ruido blanco, el estadístico pierde su distribución. La versión **aumentada** (ADF, *augmented Dickey-Fuller*) agrega $p$ retardos de la diferencia para blanquear el error. La justificación es una reparametrización exacta.

**Proposición 9.4** (la regresión de Dickey-Fuller aumentada). Sea $X_t=\sum_{j=1}^{p+1}\phi_jX_{t-j}+Z_t$ un AR($p+1$). Entonces

$$
\nabla X_t=\gamma X_{t-1}+\sum_{i=1}^{p}\delta_i\nabla X_{t-i}+Z_t,\qquad \gamma=\sum_{j=1}^{p+1}\phi_j-1=-\phi(1),\quad \delta_i=-\sum_{j=i+1}^{p+1}\phi_j,\tag{9.3}
$$

y el AR tiene una raíz unitaria ($\phi(1)=0$) si y solo si $\gamma=0$.

**Demostración · [Proposición 9.4](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-adf).** Para $j\ge2$, $X_{t-j}=X_{t-1}-\sum_{i=1}^{j-1}\nabla X_{t-i}$. Al sustituir en la ecuación, $X_t=\bigl(\sum_j\phi_j\bigr)X_{t-1}-\sum_{j\ge2}\phi_j\sum_{i=1}^{j-1}\nabla X_{t-i}+Z_t$. Al intercambiar las sumas, el coeficiente de $\nabla X_{t-i}$ es $-\sum_{j=i+1}^{p+1}\phi_j=\delta_i$. Restando $X_{t-1}$ a ambos lados queda [(9.3)](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#eq:st09-adf). Como $\phi(z)=1-\sum\phi_jz^j$, $\phi(1)=1-\sum\phi_j=-\gamma$. $\blacksquare$

∎

La regresión completa, con constante y tendencia, es

$$
\nabla X_t=\alpha+\beta t+\gamma X_{t-1}+\sum_{i=1}^{p}\delta_i\nabla X_{t-i}+e_t,
$$

y se contrasta $H_0:\gamma=0$ con $\tau$. Cuántos retardos $p$ se usan importa mucho: si faltan, $e_t$ queda correlacionado y el estadístico se desvía; si sobran, se pierde potencia. Se elige $p$ por el criterio de información de Akaike (AIC, [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html)) o con una regla como $12(n/100)^{1/4}$. Con datos mensuales hace falta cubrir la estación: la ADF sobre el logaritmo de la demanda con **0 retardos** da $-5{,}19$ y «rechaza» la raíz unitaria, con $1$ retardo $-12{,}12$; con $12$ retardos baja a $-1{,}79$ y con $14$ (los que elige el AIC) a $-2{,}12$. Los primeros dos valores no prueban estacionariedad: es la estación sin quitar la que contamina la regresión.

*Diagrama: **Anatomía de la regresión de Dickey-Fuller aumentada.** La constante recoge una deriva, la tendencia solo se incluye si la serie la tiene, $\gamma X_{t-1}$ es lo que se prueba ($H_0:\gamma=0$), los retardos blanquean el error y el error debe ser ruido blanco. Debajo, los tres casos con su valor crítico del 5 %: $-1{,}94$, $-2{,}86$ y $-3{,}41$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-7))

> **Laboratorio interactivo: Dickey-Fuller aumentado: agrega retardos a la regresión auxiliar y mira cómo cambian el estadístico y la decisión sobre una serie AR(2) con raíz unitaria**
>
> Una serie con $(1-B)(1-\psi B)X_t=Z_t$, un AR(2) con una raíz unitaria verdadera, con $\psi=-0{,}6$ y 200 datos (semilla 2026). Mueves el número de retardos $p$ de 0 a 8 y ves el estadístico $\tau$ de cada $p$ contra el valor crítico del 5 %, y la autocorrelación de los residuos de la regresión. Antes de revelar, apuesta qué decide la prueba con 0 retardos. ¿Con cuántos retardos dejan los residuos de ser autocorrelacionados? ¿Qué elige el AIC? ¿Qué pasa con $\psi=0$?
>
> La serie cumple (1 − B)(1 − ψB)X(t) = Z(t): su primera diferencia ∇X(t) = ψ ∇X(t−1) + Z(t) es un AR(1). Es un AR(2) con una raíz unitaria, así que la hipótesis nula es verdadera y un rechazo es un error. La regresión es ∇X(t) = α + γ X(t−1) + δ₁∇X(t−1) + … + δₚ∇X(t−p) + e(t), con constante, 200 datos y ruido N(0, 1) con semilla 2026. Con ψ = 0 no hace falta ningún retardo.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-lab-4

El contraste opuesto es el de **KPSS** (Kwiatkowski, Phillips, Schmidt y Shin), que invierte las hipótesis: $H_0$ es que la serie es estacionaria (alrededor de una constante o de una tendencia) y $H_1$ que tiene raíz unitaria. Con los residuos $\hat e_t$ de regresar la serie sobre una constante (o una constante y una tendencia) y sus sumas parciales $S_t=\sum_{i\le t}\hat e_i$, el estadístico es

$$
\eta=\frac{1}{n^2\,\hat s^2(l)}\sum_{t=1}^nS_t^2,
$$

con $\hat s^2(l)$ una estimación de la varianza de largo plazo con $l$ retardos y pesos de Bartlett. Si la serie es estacionaria las sumas parciales se mantienen acotadas y $\eta$ es chico; si hay raíz unitaria se disparan. Sus valores críticos de 5 % son $0{,}463$ (constante) y $0{,}146$ (constante y tendencia).

Como las nulas son opuestas, las dos pruebas se leen juntas. Con la demanda, `statsmodels` da:

| serie | ADF ($p$) | KPSS ($p$) | veredicto |
|---|---|---|---|
| niveles | $-2{,}260$ ($0{,}456$) | $0{,}250$ ($0{,}010$) | raíz unitaria |
| $\log y_t$ | $-2{,}123$ ($0{,}533$) | $0{,}065$ ($\ge0{,}10$) | **discrepan** |
| $\nabla\log y_t$ | $-5{,}028$ ($<0{,}001$) | $0{,}014$ ($\ge0{,}10$) | estacionaria |
| $\nabla_{12}\log y_t$ | $-3{,}954$ ($0{,}002$) | $0{,}157$ ($\ge0{,}10$) | estacionaria |
| $\nabla\nabla_{12}\log y_t$ | $-5{,}937$ ($<0{,}001$) | $0{,}268$ ($\ge0{,}10$) | estacionaria |

Los niveles y el logaritmo llevan constante y tendencia; las diferencias, solo constante. Los retardos de la ADF, por AIC, son $14$, $14$, $13$, $12$ y $14$. Los valores críticos de ADF al 5 % son $-3{,}43$ (con tendencia) y $-2{,}87$ (sin ella). En niveles las dos pruebas coinciden: ADF no rechaza la raíz unitaria y KPSS rechaza la estacionariedad. Con el logaritmo **discrepan** en el veredicto: ADF no rechaza (hay raíz) y KPSS tampoco (es estacionaria), porque cada una se queda con su hipótesis nula cuando no hay evidencia suficiente. Es un caso típico de poca potencia con una estación sin quitar. Al diferenciar, ADF rechaza y KPSS no en las tres series, y el veredicto es claro. Con 2005–2023 (228 meses) es el mismo: el logaritmo da ADF $-2{,}317$ y KPSS $0{,}072$, y $\nabla\nabla_{12}\log y_t$, $-5{,}669$ y $0{,}388$ ($p=0{,}08$, no rechaza).

*Diagrama: **Cuadro de decisión con ADF y KPSS.** Las dos pruebas defienden hipótesis nulas opuestas. ADF rechaza y KPSS no: estacionaria (las tres diferencias del logaritmo). ADF no rechaza y KPSS sí: raíz unitaria (la demanda en niveles). Ninguna rechaza: sin veredicto (el logaritmo). Las dos rechazan: algo no encaja, por ejemplo un cambio de nivel.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-5))

El índice de la bolsa lo confirma: en niveles, ADF $-1{,}146$ (valor $p$ $0{,}696$; crítico $-2{,}867$) no rechaza y KPSS sobre su logaritmo da $2{,}70$ ($>0{,}463$); en los rendimientos, ADF $-23{,}52$ y KPSS $0{,}101$. Es el paseo al azar del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) con una prueba formal.

Estas pruebas tienen límites. Tienen **poca potencia** (*power*) frente a un AR(1) con $\phi$ cerca de 1: con 100 datos y constante, la ADF rechaza la raíz unitaria el $13\,\%$ de las veces si $\phi=0{,}95$, el $33\,\%$ si $\phi=0{,}9$ y el $88\,\%$ si $\phi=0{,}8$ (simulación con semilla 2026). Los atípicos y los cambios de nivel las distorsionan (Perron mostró en 1989 que un cambio de nivel las inclina a no rechazar). Y con datos estacionales hay pruebas de raíces unitarias **estacionales** (*seasonal unit root tests*: HEGY, de Hylleberg, Engle, Granger y Yoo; Canova-Hansen; OCSB, de Osborn, Chui, Smith y Birchenhall). Por eso se combinan con el gráfico y el correlograma.

## Por qué la t de Dickey-Fuller no sigue una t

La regresión de Dickey-Fuller es una regresión por mínimos cuadrados común, y su $\tau$ es la t de siempre: la razón entre un coeficiente y su error estándar. Pero **no** sigue una t de Student, ni siquiera de forma aproximada en muestras grandes. La demostración muestra por qué, y de ahí sale la distribución correcta.

Sea $X_t=X_{t-1}+Z_t$ con $X_0=0$ y $Z_t\sim\mathrm{IID}(0,\sigma^2)$ (la nula), y la regresión sin constante $\nabla X_t=\gamma X_{t-1}+e_t$. Por mínimos cuadrados,

$$
\hat\gamma=\frac{\sum_{t=1}^nX_{t-1}\nabla X_t}{\sum_{t=1}^nX_{t-1}^2}=\frac{\sum_{t=1}^nX_{t-1}Z_t}{\sum_{t=1}^nX_{t-1}^2},\qquad\tau=\frac{\hat\gamma}{\sqrt{\hat s^2/\sum X_{t-1}^2}}.
$$

La clave es el numerador.

**Lema 9.5** (la suma que lo cambia todo). $\displaystyle\sum_{t=1}^nX_{t-1}Z_t=\tfrac12\Bigl(X_n^2-\sum_{t=1}^nZ_t^2\Bigr)$.

**Demostración · [Lema 9.5](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-suma).** De $X_t=X_{t-1}+Z_t$, $X_t^2=X_{t-1}^2+2X_{t-1}Z_t+Z_t^2$, es decir $X_{t-1}Z_t=\tfrac12(X_t^2-X_{t-1}^2-Z_t^2)$. Sumando de $t=1$ a $n$, los términos $X_t^2-X_{t-1}^2$ se cancelan en cadena y queda $\tfrac12(X_n^2-X_0^2)-\tfrac12\sum Z_t^2$, con $X_0=0$. $\blacksquare$

∎

En una regresión con regresores estacionarios, el numerador $\sum x_tz_t$ es una suma de términos con media cero que satisface un teorema central del límite, y el denominador tiende a una constante (ley de los grandes números): el cociente es normal. Aquí es distinto. Por el lema, el numerador es $\tfrac12(X_n^2-\sum Z_t^2)$: depende de **un solo** valor, $X_n$, que es la suma de todo el ruido, y su cuadrado no es normal. El denominador, $\sum X_{t-1}^2$, crece como $n^2$ y **no** converge a una constante: tiene una distribución propia. Esa distribución sale de la caminata, vista como un movimiento browniano (*Brownian motion*, el límite continuo de un paseo al azar: [Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/11-movimiento-browniano.html)).

**Teorema 9.6** (distribución límite de Dickey-Fuller). Si $X_t=X_{t-1}+Z_t$ con $Z_t\sim\mathrm{IID}(0,\sigma^2)$ y $W$ es un movimiento browniano estándar en $[0,1]$, la regresión sin constante da

$$
n\hat\gamma\ \Rightarrow\ \frac{\tfrac12\bigl(W(1)^2-1\bigr)}{\int_0^1W(r)^2\,dr},\qquad \tau\ \Rightarrow\ \frac{\tfrac12\bigl(W(1)^2-1\bigr)}{\bigl(\int_0^1W(r)^2\,dr\bigr)^{1/2}}.\tag{9.4}
$$

Con constante, el denominador usa $W^\mu=W-\int_0^1W$ y el numerador es $\int_0^1W^\mu\,dW=\tfrac12\bigl(W(1)^2-1\bigr)-W(1)\int_0^1W$; con constante y tendencia, $W^\mu$ se reemplaza por los residuos de regresar $W$ sobre $1$ y $r$.

**Demostración · [Teorema 9.6](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-df).** Se divide el numerador y el denominador de $n\hat\gamma$ por $n\sigma^2$ y $n^2\sigma^2$: $n\hat\gamma=\dfrac{(n\sigma^2)^{-1}\sum X_{t-1}Z_t}{(n^2\sigma^2)^{-1}\sum X_{t-1}^2}$. Por el lema [Lema 9.5](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-suma), el numerador es $\tfrac12\bigl(X_n^2/(n\sigma^2)-n^{-1}\sum Z_t^2/\sigma^2\bigr)$. Por el principio de invariancia de Donsker (se enuncia: el paseo reescalado $X_{\lfloor nr\rfloor}/(\sigma\sqrt n)$ converge en distribución a $W(r)$), $X_n/(\sigma\sqrt n)\Rightarrow W(1)$, y por la ley de los grandes números, $n^{-1}\sum Z_t^2\to\sigma^2$: el numerador converge a $\tfrac12(W(1)^2-1)$. En el denominador, $n^{-2}\sigma^{-2}\sum X_{t-1}^2=n^{-1}\sum\bigl(X_{t-1}/(\sigma\sqrt n)\bigr)^2$ es una suma de Riemann de $\int_0^1W^2$ (se enuncia, por el teorema de la aplicación continua). Los dos límites ocurren **juntos**, con el mismo $W$. Para $\tau$, el error estándar es $\hat s/(\sum X_{t-1}^2)^{1/2}$ con $\hat s^2\to\sigma^2$, y al dividir sale la segunda expresión. El caso con constante o tendencia es el mismo argumento con los residuos de la regresión de $X_t$ sobre esos términos, y da el numerador del enunciado. $\blacksquare$

∎

Esto explica dos hechos. Primero, **la distribución no es simétrica**: $W(1)^2$ es una $\chi^2_1$ (media 1, pero mediana $0{,}45$), así que $\tfrac12(W(1)^2-1)$ tiene media cero y está más veces por debajo de cero que por encima. Como el signo de $\tau$ es el de $W(1)^2-1$, $P(\tau<0)\to P(\chi^2_1<1)=0{,}683$ (en la simulación sin constante, con $n=100$, $0{,}680$). Segundo, **está corrida a la izquierda** y el desplazamiento crece con los términos deterministas: con 10 000 paseos de $100$ datos, la media de $\tau$ es $-0{,}42$ sin constante, $-1{,}54$ con constante y $-2{,}17$ con constante y tendencia.

Las consecuencias son prácticas. El 5 % inferior de $\tau$ con constante empieza en $-2{,}89$ con $n=100$ simulado ($-2{,}86$ asintótico), no en $-1{,}65$ (el de una t). Usar $-1{,}65$ rechazaría una raíz unitaria verdadera el $46{,}5\,\%$ de las veces (con constante y tendencia, el $77\,\%$), cuando el error anunciado es del $5\,\%$. El estimador $\hat\rho$ también queda sesgado a la baja: en 10 000 paseos de $100$ datos con constante, su media es $0{,}948$, y es menor que $1$ el $96\,\%$ de las veces. Los valores críticos asintóticos son:

| regresión | 1 % | 5 % | 10 % |
|---|---|---|---|
| sin constante | $-2{,}57$ | $-1{,}94$ | $-1{,}62$ |
| con constante | $-3{,}43$ | $-2{,}86$ | $-2{,}57$ |
| con constante y tendencia | $-3{,}96$ | $-3{,}41$ | $-3{,}13$ |

*Diagrama: **La distribución de τ frente a la t.** Histograma de $\tau$ (con constante) en 10 000 paseos al azar de $100$ datos con semilla 2026, y encima la densidad de una t de Student con $98$ grados de libertad. La distribución de Dickey-Fuller está corrida a la izquierda (media $-1{,}54$); su crítico del 5 % es $-2{,}89$ con $n=100$ simulado ($-2{,}86$ asintótico) y el de la t, $-1{,}65$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-6))

> **Laboratorio interactivo: La distribución del estadístico de Dickey-Fuller simulada contra la t de Student: mira lo corrida que está**
>
> Simulas 2 000 paseos al azar de $N$ datos, calculas en cada uno el estadístico $\tau$ de la regresión y lo comparas con la t de Student. Eliges si la regresión lleva constante o tendencia y el tamaño de la muestra. Antes de revelar, apuesta qué fracción de paseos rechazaría una raíz unitaria verdadera con el crítico de la t. ¿Cambia la distribución con $N$? ¿Y con la tendencia? ¿Cuánto se aleja la fracción real de la nominal en cada umbral?
>
> Cada réplica es un paseo al azar X(t) = X(t−1) + Z(t) con ruido N(0, 1); se regresa ∇X(t) sobre X(t−1) (con constante o tendencia si se pide) y se guarda t = γ̂ / e.e.(γ̂). Si el estadístico siguiera una t, el 5 % de las réplicas caería bajo −1,65. Valores críticos de Dickey-Fuller de MacKinnon para el N elegido.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-lab-1

## Identificar la estructura ARMA con la autocorrelación y la autocorrelación parcial

Con la serie ya estacionaria (aquí, $w_t=\nabla\nabla_{12}\log y_t$), la herramienta es el **correlograma** (*correlogram*): el gráfico de la autocorrelación muestral $\hat\rho(h)$ y de la parcial muestral $\hat\phi_{hh}$ contra el retardo $h$, con sus bandas. El [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) obtuvo los patrones teóricos: la autocorrelación de un MA($q$) **se corta** después de $q$ y la de un AR($p$) decae; la parcial de un AR($p$) se corta después de $p$ y la de un MA($q$) decae; en un ARMA decaen las dos.

| modelo | autocorrelación | parcial |
|---|---|---|
| AR($p$) | decae (exponencial u ondulada) | se corta después de $p$ |
| MA($q$) | se corta después de $q$ | decae |
| ARMA($p,q$) | decae desde el retardo $q+1$, sin cortarse | decae desde el retardo $p+1$, sin cortarse |
| ruido blanco | nula | nula |

*Diagrama: **El cuadro de patrones.** Autocorrelación y parcial teóricas de un AR(1) con $\phi=0{,}7$, un AR(2) con raíces complejas ($\phi=(1{,}0;-0{,}7)$), un MA(1) con $\theta=0{,}7$ y un ARMA(1,1) con $\phi=0{,}7$ y $\theta=0{,}5$. En los puros, una de las dos barras se corta; en el mixto, ninguna.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-8))

¿Cómo se decide que algo se «cortó»? Con una **banda** de ruido blanco. Si $X_t$ es ruido blanco, $\hat\rho(h)$ para $h\ge1$ es aproximadamente normal con varianza $1/n$ (cap. 1), así que $\pm1{,}96/\sqrt n$ deja fuera el 5 % de las barras solo por azar: de 20 retardos, una cae fuera. Para un MA($q$) la varianza de $\hat\rho(h)$ con $h>q$ es $\tfrac1n\bigl(1+2\sum_{j=1}^q\rho(j)^2\bigr)$ (fórmula de Bartlett, que se enuncia): la banda correcta crece con $q$. Para la parcial de un AR($p$), $\hat\phi_{hh}$ con $h>p$ también es aproximadamente $N(0,1/n)$.

> **Laboratorio interactivo: El juego de identificar: una serie misteriosa, sus dos correlogramas y tú eliges p y q**
>
> Una serie simulada de un ARMA que no conoces (semilla 2026, de 60 a 480 datos) con su autocorrelación y su parcial muestrales y las bandas. Eliges $p$ y $q$ y pulsas «Comprobar»: ves el modelo verdadero, las barras teóricas encima de las muestrales y el marcador de aciertos. ¿Cuál es más fácil de identificar, un AR o un MA? ¿Qué cambia con $n=60$? ¿Por qué el ARMA(1,1) casi siempre engaña?
>
> Regla de lectura: AR(p), la parcial se corta después de p y la autocorrelación decae; MA(q), la autocorrelación se corta después de q y la parcial decae; ARMA, las dos decaen; ruido blanco, ninguna sale de la banda. Los MA se escriben aquí X(t) = Z(t) + θ₁Z(t−1) + … (el signo del cap. 4). Mira primero el corte y después el decaimiento; con pocos datos, 1 de cada 20 barras sale de la banda solo por azar.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-lab-2

**El correlograma de la demanda.** La identificación es exploratoria: mira los 240 meses, también 2024, que no entra en la estimación ni en el pronóstico. Con los 227 valores de $w_t$, la banda es $\pm1{,}96/\sqrt{227}=\pm0{,}130$. La autocorrelación vale $r_1=-0{,}317$, $r_{11}=0{,}161$, $r_{12}=-0{,}451$ y $r_{13}=0{,}163$: una barra negativa en el retardo 1, un pico negativo en el 12 y dos «ecos» positivos a su lado. La parcial tiene $\hat\phi_{11}=-0{,}318$ y $\hat\phi_{12,12}=-0{,}316$ (los de `statsmodels`; con el divisor $n$ de Durbin-Levinson, $-0{,}317$ y $-0{,}296$) y decae despacio: $-0{,}239$, $-0{,}212$ en los retardos 2 y 3. Es la huella de un MA(1) multiplicado por un MA estacional de periodo 12, que el [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html) calculó con la forma $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\rho(13)=\theta\Theta/\bigl[(1+\theta^2)(1+\Theta^2)\bigr]$. Con 2005–2023 ($n=215$, banda $\pm0{,}134$) salen $r_1=-0{,}322$, $r_{11}=0{,}173$, $r_{12}=-0{,}459$, $r_{13}=0{,}176$, $\hat\phi_{11}=-0{,}324$ y $\hat\phi_{12,12}=-0{,}330$: la misma lectura. Los pasajeros dan la misma imagen ($r_1=-0{,}341$, $r_{12}=-0{,}387$).

*Diagrama: **Los correlogramas de $w_t$.** Arriba la serie $w_t=\nabla\nabla_{12}\log y_t$ con los meses del choque marcados. Abajo, la autocorrelación (retardos 1 a 36) y la parcial con la banda $\pm0{,}130$ (los 240 meses): corte en el retardo 1 y pico en el 12, ambos negativos, ecos positivos en 11 y 13, y una parcial que decae despacio.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-9))

Con esa fórmula se obtienen valores iniciales por el **método de los momentos** (*method of moments*): igualar la autocorrelación teórica con la muestral y despejar. De $\rho(1)=-\theta/(1+\theta^2)=-0{,}317$ sale $0{,}317\,\theta^2-\theta+0{,}317=0$, de raíces $0{,}357$ y $2{,}80$ (producto $1$: $\theta$ y $1/\theta$ dan la misma autocorrelación, [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html)); se toma la invertible, $\tilde\theta=0{,}357$. Con $r_{12}=-0{,}451$, $\tilde\Theta=0{,}630$. Entonces $\rho(11)=\rho(13)$ valen $0{,}143$ contra $0{,}161$ y $0{,}163$ observadas: dentro de la banda. Son puntos de partida que el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) mejora.

**El choque de 2020 en el correlograma.** Entre abril y junio de 2020 la demanda baja (el confinamiento) y vuelve. En $w_t$ un choque puntual deja una huella de **cuatro** puntos.

**Proposición 9.7** (la huella de un atípico aditivo en la doble diferencia). Si $x_t=n_t+\omega\,\mathbb 1\{t=t_0\}$ (un **atípico aditivo**, *additive outlier*: un valor aislado fuera de lugar), entonces $\nabla\nabla_{12}x_t=\nabla\nabla_{12}n_t+\omega\,(\delta_{t,t_0}-\delta_{t,t_0+1}-\delta_{t,t_0+12}+\delta_{t,t_0+13})$, donde $\delta$ es la delta de Kronecker.

**Demostración · [Proposición 9.7](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-eco).** Por linealidad basta aplicar el operador a $\mathbb 1\{t=t_0\}$. Como $\nabla\nabla_{12}=(1-B)(1-B^{12})=1-B-B^{12}+B^{13}$ y $B^k\mathbb 1\{t=t_0\}=\mathbb 1\{t-k=t_0\}=\mathbb 1\{t=t_0+k\}$, se obtiene $\mathbb 1\{t=t_0\}-\mathbb 1\{t=t_0+1\}-\mathbb 1\{t=t_0+12\}+\mathbb 1\{t=t_0+13\}$. $\blacksquare$

∎

Con la demanda: $w_t$ vale $-0{,}071$ en abril de 2020 ($-3{,}65$ desviaciones típicas) y $+0{,}072$ en junio de 2020 ($+3{,}68$), y un año después $+0{,}100$ en abril de 2021 ($+5{,}12$): son los dos extremos y los ecos del patrón $(1,-1,-1,1)$. Hasta diciembre de 2019 ($n=167$, banda $\pm0{,}152$) la autocorrelación de $w_t$ es más limpia: $r_1=-0{,}462$, $r_{12}=-0{,}402$ y fuera de la banda solo los retardos 1, 5, 11, 12 y 13; con toda la serie, 11 de los 36 retardos salen. El choque achata el pico del retardo 1 y ensucia el resto. La conclusión es que el patrón MA(1)×MA(12) es sólido y que **hay un atípico que modelar**; los capítulos siguientes lo hacen.

## La autocorrelación extendida y otras ayudas

Cuando la autocorrelación y la parcial decaen las dos (un ARMA mixto), el correlograma no basta para leer $(p,q)$. La **autocorrelación extendida** (EACF, *extended autocorrelation function*, de Tsay y Tiao) ofrece una tabla. Para cada orden autorregresivo $k$ se ajusta por mínimos cuadrados un AR($k$) y se mira la autocorrelación de los residuos; para $j\ge1$ se repite incluyendo como regresores $j$ retardos de los residuos de las iteraciones anteriores, lo que corrige el sesgo del AR($k$) cuando hay una parte MA. La entrada $(k,j)$ es la autocorrelación en el retardo $j+1$ de la serie filtrada con los coeficientes AR de esa regresión. Si $k\ge p$, la serie filtrada es un MA($q$) y su autocorrelación se anula pasados $q$ retardos, así que para $k\ge p$ y $j\ge q$ la entrada es nula: en la tabla de cruces (fuera de la banda $\pm2/\sqrt n$) y círculos (dentro) aparece un **triángulo de círculos con vértice en $(p,q)$**.

*Diagrama: **La tabla de la autocorrelación extendida.** Con 300 datos simulados de un ARMA(1,1) ($\phi=0{,}6$, $\theta=0{,}5$, semilla 2026), las filas son $k=0,\dots,6$ y las columnas $j=0,\dots,8$. Los círculos forman un triángulo cuyo vértice cae en $(1,1)$, los órdenes verdaderos. La fila $0$ es la autocorrelación de la serie sin filtrar, que decae sin cortarse.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#09-diagrama-10))

Otras ayudas, todas **sugerencias** que el diagnóstico confirma. Los **criterios de información** de Akaike y bayesiano (AIC y BIC, [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html)) deciden entre dos modelos que el correlograma deja igual de plausibles. La **selección automática** (`pmdarima.auto_arima`, `forecast::auto.arima`) elige las diferencias con pruebas (KPSS, ADF, OCSB) y los órdenes por criterio de información: sirve de punto de partida, no reemplaza mirar el gráfico. El **sobreajuste** (*overfitting*) comprueba el modelo agregándole un término, que debe salir no significativo. Y los programas oficiales de desestacionalización (X-13ARIMA-SEATS, del Census Bureau de EE. UU., y TRAMO-SEATS, del Banco de España) prueban la transformación, las diferencias y modelos candidatos, entre ellos el de las líneas aéreas, e incorporan atípicos e intervenciones.

**La propuesta para la demanda.** Con lo de este capítulo: se toma el **logaritmo** ($\lambda=0$), una diferencia regular y una estacional ($d=D=1$, $s=12$), el correlograma de $w_t$ tiene un corte en el retardo 1 y un pico en el 12: un MA(1) regular y un MA(1) estacional. Y el choque de abril a junio de 2020 se modela con una variable indicadora para cada mes.

**Ejemplo 9.8** (el modelo propuesto para la demanda). Sea $y_t$ la demanda en GWh. El modelo propuesto es: aerolíneas sobre el logaritmo, con tres **variables de intervención** (*intervention variables*) $I_t^{(k)}$, $k=1,2,3$, iguales a $1$ en abril, mayo y junio de 2020 respectivamente y $0$ en los demás meses,

$$
\log y_t=\sum_{k=1}^3\omega_kI_t^{(k)}+N_t,\qquad \nabla\nabla_{12}N_t=(1-\theta B)(1-\Theta B^{12})Z_t,\quad Z_t\sim\mathrm{RB}(0,\sigma^2),\tag{9.5}
$$

con $\theta,\Theta\in(0,1)$ (el signo del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html): `statsmodels` reporta $-\theta$ y $-\Theta$). Es un SARIMA(0,1,1)(0,1,1)₁₂ con tres atípicos aditivos. El [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) estima los parámetros $\omega_1,\omega_2,\omega_3,\theta,\Theta$ y $\sigma^2$, y el [cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html) comprueba que los residuos son ruido blanco y justifica la intervención.

### Práctica (en la terminal): Aplica `adfuller` y `kpss` a la demanda eléctrica en niveles, en logaritmos y diferenciada, y lee los correlogramas de la doble diferencia

Vas a correr las dos pruebas sobre las cinco series de la tabla de la sección 3, a variar los retardos de la ADF y a dibujar los correlogramas de $w_t$. Trabaja en la carpeta `series` del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html), con el entorno activado; si llegas directo, créala como dice el cap. 1 y baja los datos con `curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py` (en Windows, `curl.exe`).

```
# Windows
cd $HOME\series
.venv\Scripts\activate

# macOS y Linux
cd ~/series
source .venv/bin/activate
```

1. Guarda este programa como `identificacion.py`.

```
"""Cap. 9: identificación de la demanda eléctrica (Box-Cox, ADF, KPSS y correlogramas).
Uso: python identificacion.py   (en la carpeta series, con el entorno activado; escribe identificacion.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from statsmodels.tsa.stattools import acf, adfuller, kpss, pacf

from series import demanda

warnings.filterwarnings("ignore")
y = demanda()                                 # 240 meses, enero de 2005 a diciembre de 2024
ly = np.log(y)

_, lam = stats.boxcox(y.values)
print(f"Box-Cox por máxima verosimilitud: λ = {lam:.3f} (el logaritmo es λ = 0)\n")

casos = [
    ("niveles", y, "ct"),
    ("logaritmo", ly, "ct"),
    ("∇ log", ly.diff().dropna(), "c"),
    ("∇12 log", ly.diff(12).dropna(), "c"),
    ("∇∇12 log", ly.diff().diff(12).dropna(), "c"),
]
print(f"{'serie':<10}{'reg':>4}{'ret':>5}{'ADF':>9}{'p':>8}   {'KPSS':>6}{'p':>6}   crítico ADF 5 %")
for nombre, serie, reg in casos:
    a = adfuller(serie, regression=reg, autolag="AIC")
    k = kpss(serie, regression=reg, nlags="auto")
    print(f"{nombre:<10}{reg:>4}{a[2]:>5}{a[0]:>9.3f}{a[1]:>8.3f}   {k[0]:>6.3f}{k[1]:>6.2f}   {a[4]['5%']:.3f}")

print("\nADF del logaritmo según los retardos (constante y tendencia):")
for p in (0, 1, 12, 14):
    a = adfuller(ly, regression="ct", maxlag=p, autolag=None)
    print(f"  {p:>2} retardos: ADF {a[0]:.3f}, p {a[1]:.3f}")

w = ly.diff().diff(12).dropna()
r = acf(w, nlags=36, fft=False)
pa = pacf(w, nlags=36)
banda = 1.96 / np.sqrt(len(w))
print(f"\nw = ∇∇12 log: n = {len(w)}, banda ±{banda:.3f}")
print("autocorrelación r1, r11, r12, r13:", [round(float(r[h]), 3) for h in (1, 11, 12, 13)])
print("parcial φ11 y φ12,12:", [round(float(pa[h]), 3) for h in (1, 12)])
print("retardos de la autocorrelación fuera de la banda:", [h for h in range(1, 37) if abs(r[h]) > banda])

fig, ejes = plt.subplots(1, 3, figsize=(13, 3.6))
ejes[0].plot(w.index, w.values, lw=1)
ejes[0].set_title("w = ∇∇12 log y")
for eje, v, tit in ((ejes[1], r, "autocorrelación"), (ejes[2], pa, "autocorrelación parcial")):
    eje.bar(range(1, 37), v[1:], width=0.3)
    eje.axhline(banda, ls="--", c="gray")
    eje.axhline(-banda, ls="--", c="gray")
    eje.set_title(tit)
plt.tight_layout()
plt.savefig("identificacion.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python identificacion.py

# macOS y Linux
python3 identificacion.py
```

3. En R, `tseries::adf.test(x, k = 14)` y `tseries::kpss.test(x, null = "Trend")` hacen lo mismo (se instalan con `install.packages`; en webR, https://webr.r-wasm.org/latest/, puede que no estén), y `stats::acf` y `stats::pacf` dibujan los correlogramas.

**Qué observar:** que en niveles ADF y KPSS coinciden ($-2{,}260$ no rechaza; $0{,}250$ rechaza) y que en el logaritmo **discrepan** ($-2{,}123$ no rechaza y $0{,}065$ tampoco). Que con $0$ retardos la ADF del logaritmo da $-5{,}194$ y «rechaza» una raíz unitaria que con $12$ o $14$ retardos no se descarta ($-1{,}788$ y $-2{,}123$). Que tras $\nabla$, $\nabla_{12}$ y $\nabla\nabla_{12}$ ADF rechaza y KPSS no. Y que $w_t$ tiene $r_1=-0{,}317$, $r_{12}=-0{,}451$, $r_{11}=0{,}161$ y $r_{13}=0{,}163$, con 11 de los 36 retardos fuera de la banda $\pm0{,}130$.

> **En la práctica.** **Dónde vive la identificación.** Los operadores de sistemas eléctricos, las áreas de planificación de redes y los equipos de ventas e inventarios identifican así sus modelos de pronóstico. En Python: `statsmodels.tsa.stattools` (`adfuller`, `kpss`, `acf`, `pacf`), `scipy.stats.boxcox` y `pmdarima` (`ndiffs`, `nsdiffs`, `auto_arima`); en R: `forecast` (`BoxCox.lambda`, `ndiffs`, `auto.arima`), `tseries` y `urca`.

## Ejercicios

**Ejercicio 9.1** ★☆☆. Una serie de conteos de llamadas tiene varianza igual a su media. ¿Qué $\lambda$ de Box-Cox la estabiliza? ¿Y si la desviación típica fuera proporcional a la media?

**Pista.** Usa $\operatorname{sd}(Y)=c\,\mu^{1-\lambda}$ de [Proposición 9.3](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-delta) y escribe la desviación en términos de $\mu$ en cada caso.

**Solución.** Varianza igual a la media significa $\operatorname{sd}=\mu^{1/2}$, así que $1-\lambda=\tfrac12$ y $\lambda=\tfrac12$: la raíz cuadrada. Si $\operatorname{sd}=c\,\mu$, $1-\lambda=1$, $\lambda=0$: el logaritmo.

**Ejercicio 9.2** ★☆☆. Para el logaritmo de una serie con tendencia, una ADF con constante y tendencia da $\tau=-2{,}12$ y un KPSS con tendencia da $0{,}065$. Los críticos del 5 % son $-3{,}43$ y $0{,}146$. ¿Qué dice cada prueba y qué harías?

**Pista.** Recuerda cuál es la hipótesis nula de cada una.

**Solución.** ADF no rechaza la raíz unitaria ($-2{,}12>-3{,}43$) y KPSS no rechaza la estacionariedad ($0{,}065<0{,}146$): cada una se queda con su nula y el veredicto no es claro. Se grafica, se diferencia (aquí también por estación), y se vuelve a probar.

**Ejercicio 9.3** ★★☆. Con $r_1=-0{,}317$ y $r_{12}=-0{,}451$ de $w_t=\nabla\nabla_{12}\log y_t$, calcula por momentos $\tilde\theta$ y $\tilde\Theta$ del modelo de las líneas aéreas y explica por qué se toma la raíz menor que $1$.

**Pista.** Resuelve $r\,\theta^2+\theta+r=0$ y recuerda lo que dice la proposición del cap. 5 sobre $\theta$ y $1/\theta$.

**Solución.** De $\rho=-\theta/(1+\theta^2)$ sale $\theta=\bigl(-1\pm\sqrt{1-4\rho^2}\bigr)/(2\rho)$, dos raíces de producto $1$. Con $\rho=-0{,}317$ son $0{,}357$ y $2{,}80$; con $\rho=-0{,}451$, $0{,}630$ y $1{,}59$. Las dos dan la misma autocorrelación, pero solo la menor que $1$ hace invertible el MA: $\tilde\theta=0{,}357$ y $\tilde\Theta=0{,}630$.

**Ejercicio 9.4** ★★☆. Un **cambio de nivel** (*level shift*) es $x_t=n_t+\omega\,\mathbb 1\{t\ge t_0\}$. Calcula qué deja en $\nabla\nabla_{12}x_t$ y compara con la huella de un atípico aditivo de la proposición [Proposición 9.7](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-eco).

**Pista.** La diferencia regular de un escalón es una delta; luego aplica $\nabla_{12}$.

**Solución.** $\nabla\mathbb 1\{t\ge t_0\}=\mathbb 1\{t=t_0\}$ y $\nabla_{12}\mathbb 1\{t=t_0\}=\mathbb 1\{t=t_0\}-\mathbb 1\{t=t_0+12\}$. Un cambio de nivel deja dos picos de signo opuesto separados por doce meses, $\omega$ y $-\omega$; un atípico aditivo deja cuatro, $(\omega,-\omega,-\omega,\omega)$ en $t_0,t_0+1,t_0+12,t_0+13$.

**Ejercicio 9.5** ★★☆. Si $Y=\mu(1+\varepsilon)$ con $\varepsilon$ pequeño de media cero y desviación $\sigma_\varepsilon$, demuestra que $\operatorname{Var}(\log Y)\approx\sigma_\varepsilon^2$ aunque $\mu$ cambie. En la demanda, la desviación de los 12 meses entre su media vale $0{,}0551$ en 2005 y $0{,}0596$ en 2024, y la desviación del logaritmo, $0{,}0542$ y $0{,}0586$. ¿Qué indica?

**Pista.** $\log(1+\varepsilon)\approx\varepsilon$ para $\varepsilon$ pequeño.

**Solución.** $\log Y=\log\mu+\log(1+\varepsilon)\approx\log\mu+\varepsilon$, de varianza $\sigma_\varepsilon^2$ constante. La variación relativa de la demanda apenas cambia entre 2005 y 2024 aunque el nivel se multiplicó por $1{,}8$, y la desviación del logaritmo la reproduce: la variación es un porcentaje del nivel y el logaritmo la vuelve estable.

**Ejercicio 9.6** ★★★. **Potencia.** Simula con `np.random.default_rng(2026)` 5 000 series AR(1) de $100$ datos con $\phi=0{,}95$, $0{,}9$ y $0{,}8$ (con 50 datos de calentamiento), aplica la regresión de Dickey-Fuller con constante y cuenta cuántas veces $\tau<-2{,}89$. Explica el resultado.

**Pista.** Para cada serie $x$, regresa `np.diff(x)` sobre una constante y `x[:-1]` y divide el coeficiente de $x_{t-1}$ por su error estándar.

**Solución.** Salen aproximadamente $0{,}13$, $0{,}33$ y $0{,}88$. Cuanto más cerca de la raíz unitaria, más se parece la serie a un paseo en 100 datos: con $\phi=0{,}95$ la prueba rechaza solo $13$ de cada $100$ veces una nula falsa. Tiene poca potencia frente a alternativas cercanas, y por eso se complementa con KPSS, el gráfico y el correlograma.

**Ejercicio 9.7** ★★★. Usando el lema [Lema 9.5](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-suma) y el teorema [Teorema 9.6](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html#st09-df), demuestra que $P(\tau<0)\to2\Phi(1)-1\approx0{,}683$ en la regresión sin constante, y que, sin embargo, $E\bigl[\sum_tX_{t-1}Z_t\bigr]=0$ para todo $n$. ¿De dónde viene entonces el desplazamiento de $\tau$ hacia la izquierda?

**Pista.** El signo de $\tau$ es el de $\sum X_{t-1}Z_t$ porque el denominador es positivo. ¿Cuánto vale $E[X_{t-1}Z_t]$?

**Solución.** El signo de $\tau$ es el del numerador, que en el límite es $W(1)^2-1$; como $W(1)\sim N(0,1)$, $P(W(1)^2<1)=2\Phi(1)-1=0{,}683$. La media del numerador es cero porque $X_{t-1}$ depende solo de $Z_s$ con $s<t$ y $E[X_{t-1}Z_t]=0$. Pero $\tau$ es un cociente, y el numerador no baja de $-\tfrac12$ mientras que sube sin cota con un denominador que también crece: la masa queda a la izquierda y la media de $\tau$ es negativa ($-0{,}42$ sin constante con $n=100$) aunque el numerador tenga media cero.

## Con la IA

### Prompt para la IA: Revisa mi identificación

```
Te paso una serie (descripción y frecuencia), la transformación y las diferencias que apliqué, la tabla de ADF y KPSS de cada paso (estadístico, crítico y retardos) y la autocorrelación y la parcial de la serie final con su banda. Dime, en este orden: dónde ADF y KPSS discrepan y qué significa; si los retardos de la ADF cubren la estación; si hay señales de diferenciar de más; qué se corta y qué decae, y con qué $(p,q)$ y $(P,Q)$ lo explicas; y qué atípicos podrían distorsionarlo todo y cómo lo comprobarías.
```

## La idea clave

Identificar es proponer un modelo en tres pasos: estabilizar la varianza con Box-Cox (el logaritmo es el límite $\lambda\to0$ y estabiliza una variación proporcional al nivel), estabilizar la media diferenciando lo justo (guiándose por la varianza, el correlograma y la pareja ADF-KPSS, de nulas opuestas) y leer el correlograma de lo que queda para fijar $p$, $q$, $P$ y $Q$. La t de Dickey-Fuller no sigue una t: por el lema de la suma, su límite es asimétrico y corrido a la izquierda, con crítico del 5 % de $-2{,}86$ y no $-1{,}65$. Con la demanda sale el modelo de las líneas aéreas sobre el logaritmo, con una intervención para abril a junio de 2020.

*Primero se hace estacionaria la serie, luego se leen los correlogramas para proponer los órdenes.*

## Pruébate

### Pruébate

- **¿Qué es el logaritmo para la familia de Box-Cox?**
  Respuesta: El límite de $(y^\lambda-1)/\lambda$ cuando $\lambda\to0$, el cociente incremental de $e^{\lambda\log y}$ en $0$.
- **¿Qué $\lambda$ estabiliza una varianza proporcional a la media?**
  Respuesta: $\lambda=\tfrac12$ (raíz cuadrada), por el método delta.
- **¿Qué tienen de opuesto la ADF y la KPSS?**
  Respuesta: Sus hipótesis nulas: la ADF parte de una raíz unitaria y la KPSS de la estacionariedad.
- **¿Por qué $\tau$ de Dickey-Fuller no sigue una t?**
  Respuesta: El numerador es $\tfrac12(X_n^2-\sum Z_t^2)$, un cuadrado, y el denominador converge a una variable aleatoria $\int W^2$, no a una constante.
- **¿Cuántos retardos debe tener la ADF con datos mensuales?**
  Respuesta: Los que blanqueen el error, por AIC o al menos 12; con $0$ la estación la hace «rechazar» sin motivo.
- **¿Qué patrón deja un MA(1) en el correlograma?**
  Respuesta: La autocorrelación se corta después del retardo 1 y la parcial decae.
- **¿Qué huella deja un atípico aditivo en $\nabla\nabla_{12}x_t$?**
  Respuesta: Cuatro puntos, $(\omega,-\omega,-\omega,\omega)$ en $t_0,t_0+1,t_0+12,t_0+13$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de Phillips-Perron y en qué se diferencia de la ADF?
   Pista: busca «Phillips-Perron test non-parametric correction ADF».
2. ¿Qué son las pruebas de raíz unitaria con cambio estructural de Zivot y Andrews?
   Pista: busca «Zivot-Andrews unit root test structural break».
3. ¿Qué es la prueba DF-GLS de Elliott, Rothenberg y Stock y por qué tiene más potencia que la ADF?
   Pista: busca «DF-GLS test local to unity detrending».
4. ¿Qué son las pruebas de raíces unitarias estacionales HEGY, Canova-Hansen y OCSB?
   Pista: busca «HEGY seasonal unit root test nsdiffs».
5. ¿Qué son las superficies de respuesta de MacKinnon para los valores críticos?
   Pista: busca «MacKinnon response surface unit root critical values».
6. ¿Cómo se eligen los retardos de la ADF con el criterio de información modificado de Ng y Perron?
   Pista: busca «Ng Perron modified AIC lag selection unit root».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · de Hyndman y Athanasopoulos: el libro libre en línea; el repositorio tiene su fuente y el enlace a la versión web, en inglés
- [Dickey–Fuller test](https://en.wikipedia.org/wiki/Dickey%E2%80%93Fuller_test) · la prueba, su distribución y sus tres variantes, en inglés
- [KPSS test](https://en.wikipedia.org/wiki/KPSS_test) · la prueba con la estacionariedad como hipótesis nula, en inglés
- [Power transform](https://en.wikipedia.org/wiki/Power_transform) · Box-Cox y Yeo-Johnson, en inglés
- [statsmodels: adfuller](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.adfuller.html) · la ADF en Python, con la selección de retardos
- [statsmodels: kpss](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.kpss.html) · la KPSS en Python
- [SciPy: boxcox](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.boxcox.html) · la transformación y su λ por máxima verosimilitud

---

# Estimación de parámetros y selección del modelo

*El cap. 9 propuso el modelo de las líneas aéreas sobre el logaritmo de la demanda; falta ponerle números. Ajustado a 2005–2023 con las tres variables de intervención de abril a junio de 2020, da $\hat\theta=0{,}541$ (error estándar $0{,}058$) y $\hat\Theta=0{,}758$ ($0{,}065$), con AIC $-1\,280{,}69$; sin la intervención, un solo mes atípico ($-5{,}7$ desviaciones) corrompe todo y el AIC prefiere un modelo con un parámetro de más. Este capítulo recorre cómo se estima: Yule-Walker, Durbin-Levinson (con su demostración), mínimos cuadrados y verosimilitud condicional, la verosimilitud exacta como producto de las densidades de las innovaciones y el filtro de Kalman, que la calcula en forma recursiva (demostrado con la esperanza condicional de normales conjuntas). Cierra con la normalidad asintótica de los estimadores y con los criterios AIC y BIC.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html) propuso el modelo de las líneas aéreas, $\nabla\nabla_{12}\log y_t=(1-\theta B)(1-\Theta B^{12})Z_t$, para el logaritmo de la demanda. Un orden no es todavía un modelo: faltan $\theta$, $\Theta$, $\sigma^2$ y cuánta confianza merecen, y comparar modelos con los criterios de información de Akaike (*Akaike information criterion*, AIC) y bayesiano (*Bayesian information criterion*, BIC). **Estimar** es elegir, dentro de la familia propuesta, el miembro que mejor describe los datos; es el segundo paso del ciclo de Box y Jenkins, y el [cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html) revisa lo que este capítulo produce.

> **Imagínalo así.** Un sastre ya sabe que el cliente necesita un traje de dos piezas (el orden). Falta tomar medidas. Con una cinta rápida saca cuatro cifras y corta (Yule-Walker). Con paciencia, prueba y corrige hasta que calza (máxima verosimilitud). Y cada bolsillo extra cuesta tela: solo vale la pena si el traje mejora claramente (AIC y BIC).

Se usan la predicción lineal y la matriz de Toeplitz del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html), la ecuación de Yule-Walker del [cap. 4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html), la invertibilidad del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html) y los modelos estacionales del [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html). La verosimilitud y su máximo son de [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html).

*Diagrama: **Qué método estima qué.** Si el modelo es solo autorregresivo, Yule-Walker o mínimos cuadrados resuelven un sistema lineal. Si hay parte de promedios móviles no hay forma cerrada: se maximiza la verosimilitud, condicional (rápida, aproximada) o exacta (innovaciones o filtro de Kalman), y los métodos rápidos dan los valores iniciales. Todo termina en estimadores, errores estándar y $\ln L$, que alimentan el AIC y el BIC.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-1))

## Las ecuaciones de Yule-Walker

El cap. 4 demostró que las autocovarianzas de un autorregresivo (*autoregressive*, AR) de orden $p$ causal mezclan los coeficientes con ellas mismas. Si se conocieran, se despejarían los coeficientes; como no, se reemplazan por las muestrales. Es el **método de los momentos** (*method of moments*): igualar los momentos del modelo a los de la muestra.

**Teorema 10.1** (ecuaciones de Yule-Walker). Sea $X_t=\phi_1X_{t-1}+\cdots+\phi_pX_{t-p}+Z_t$ un AR($p$) causal con $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Entonces $\phi=(\phi_1,\dots,\phi_p)^\top$ y $\sigma^2$ cumplen

$$
\Gamma_p\,\phi=\gamma_p,\qquad \sigma^2=\gamma(0)-\phi^\top\gamma_p,\tag{10.1}
$$

con $\Gamma_p=[\gamma(i-j)]_{i,j=1}^p$ y $\gamma_p=(\gamma(1),\dots,\gamma(p))^\top$. Además $\phi$ es el vector de coeficientes del mejor predictor lineal de $X_{p+1}$ a partir de $X_p,\dots,X_1$, y $\sigma^2$ es su error cuadrático medio.

**Demostración · [Teorema 10.1](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-yw).** La ecuación del cap. 4 dice $\gamma(h)-\sum_{k=1}^p\phi_k\gamma(h-k)=0$ para $h=1,\dots,p$ y $=\sigma^2$ para $h=0$. Las $p$ primeras son la fila $h$ de $\Gamma_p\phi=\gamma_p$, y la de $h=0$ da $\sigma^2=\gamma(0)-\phi^\top\gamma_p$. Es el sistema de predicción del cap. 3 con $n=p$: el predictor óptimo con $p$ valores tiene coeficientes $\Gamma_p^{-1}\gamma_p=\phi$ y error $\sigma^2$. $\blacksquare$

∎

Reemplazando $\gamma$ por $\hat\gamma$ (divisor $n$, como en el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html)) sale el estimador.

**Definición 10.2** (estimador de Yule-Walker). Dada una serie $x_1,\dots,x_n$, el **estimador de Yule-Walker** (*Yule-Walker estimator*) de orden $p$ es $\hat\phi=\hat\Gamma_p^{-1}\hat\gamma_p$ y $\hat\sigma^2=\hat\gamma(0)-\hat\phi^\top\hat\gamma_p$, donde $\hat\Gamma_p=[\hat\gamma(i-j)]$ y $\hat\gamma(h)=\frac1n\sum_{t=1}^{n-h}(x_t-\bar x)(x_{t+h}-\bar x)$.

**Proposición 10.3** (la matriz muestral de Toeplitz es invertible). Si $\hat\gamma(0)>0$, $\hat\Gamma_p$ es definida positiva para todo $p<n$.

**Demostración · [Proposición 10.3](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-yw-inv).** Sea $d_t=x_t-\bar x$ para $1\le t\le n$ y $d_t=0$ fuera de ese rango. Para todo entero $s$, $\sum_{t\in\mathbb Z}d_{t-i}d_{t-j}=\sum_sd_sd_{s+i-j}=n\hat\gamma(i-j)$ (el divisor $n$ es justo el que cuenta cada producto una vez). Entonces, para $c\in\mathbb R^p$, $c^\top\hat\Gamma_pc=\frac1n\sum_{t\in\mathbb Z}\bigl(\sum_{k=1}^pc_kd_{t-k}\bigr)^2\ge0$. Si fuera $0$, todos los números $\sum_kc_kd_{t-k}$ serían cero, que son los coeficientes del producto de polinomios $C(z)D(z)$ con $C(z)=\sum_kc_kz^k$ y $D(z)=\sum_td_tz^t$. Pero $D\ne0$ (porque $\hat\gamma(0)>0$) y el producto de dos polinomios no nulos no es nulo: luego $c=0$. $\blacksquare$

∎

Con el divisor $n-h$ no se garantiza (cap. 1). Sin demostrar: el AR de Yule-Walker es siempre causal.

**Un ejemplo.** Con 200 datos de un AR(2) con $\phi=(0{,}5;\,0{,}3)$ (semilla 2026) salen $\hat\gamma(0)=1{,}5243$, $\hat\gamma(1)=0{,}8343$ y $\hat\gamma(2)=0{,}7870$. El sistema $\begin{pmatrix}1{,}5243&0{,}8343\\0{,}8343&1{,}5243\end{pmatrix}\hat\phi=\begin{pmatrix}0{,}8343\\0{,}7870\end{pmatrix}$ da $\hat\phi=(0{,}378;\,0{,}309)$ y $\hat\sigma^2=1{,}5243-0{,}378\cdot0{,}8343-0{,}309\cdot0{,}7870=0{,}9655$.

*Diagrama: **Yule-Walker con números.** Cuatro pasos para el AR(2) simulado: restar la media, estimar $\hat\gamma(0),\hat\gamma(1),\hat\gamma(2)$ con divisor $n$, armar $\hat\Gamma$ y $\hat\gamma$ (las diagonales de $\hat\Gamma$ repiten el mismo valor) y resolver el sistema. Resultado: $\hat\phi=(0{,}378;\,0{,}309)$, $\hat\sigma^2=0{,}9655$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-2))

Es la receta más rápida, pero solo para modelos autorregresivos: con una media móvil el sistema no es lineal (en un MA(1), $\rho(1)=\theta_1/(1+\theta_1^2)$ es cuadrática y sin solución real si $|\hat\rho(1)|>1/2$). Está en `statsmodels` (`yule_walker`) y en R (`ar.yw`).

## El algoritmo de Durbin-Levinson

Resolver $\hat\Gamma_p\phi=\hat\gamma_p$ cuesta del orden de $p^3$, y casi nunca se sabe $p$: conviene que la solución de orden $n$ sirva para el $n+1$. La estructura de Toeplitz lo permite. Es el algoritmo que el cap. 3 nombró y que da, de paso, la parcial.

> **Imagínalo así.** En un rompecabezas armado hasta la pieza $n$, la $n+1$ no obliga a desarmar nada. Durbin-Levinson hace lo mismo: la fila nueva sale de la anterior con un solo número nuevo, la parcial.

**Teorema 10.4** (recursión de Durbin-Levinson). Sea $\{X_t\}$ estacionario de media cero con autocovarianza $\gamma$, $\gamma(0)>0$ y $\gamma(h)\to0$. Sean $\phi_n=(\phi_{n1},\dots,\phi_{nn})^\top$ los coeficientes del mejor predictor lineal $\hat X_{n+1}=\sum_{j=1}^n\phi_{nj}X_{n+1-j}$ y $v_n$ su error cuadrático medio, con $v_0=\gamma(0)$. Entonces

$$
\phi_{n+1,n+1}=\frac{1}{v_n}\Bigl[\gamma(n+1)-\sum_{j=1}^n\phi_{nj}\,\gamma(n+1-j)\Bigr],\tag{10.2}
$$

$$
\phi_{n+1,j}=\phi_{nj}-\phi_{n+1,n+1}\,\phi_{n,n+1-j}\quad(j=1,\dots,n),\qquad v_{n+1}=v_n\bigl(1-\phi_{n+1,n+1}^2\bigr).\tag{10.3}
$$

Y $\phi_{nn}$ es la autocorrelación parcial en el retardo $n$.

**Demostración · [Teorema 10.4](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-dl).** Sea $H=\operatorname{span}\{X_2,\dots,X_{n+1}\}$, que tiene $n$ generadores. Por estacionariedad, el mejor predictor de $X_{n+2}$ dado $H$ es $\sum_j\phi_{nj}X_{n+2-j}$ (el mismo problema del cap. 3, corrido un lugar), con error $v_n$. Y el de $X_1$ dado $H$ es $\sum_j\phi_{nj}X_{1+j}$: predecir hacia atrás da las mismas ecuaciones normales porque $\gamma$ es par. Sea $U=X_1-\sum_j\phi_{nj}X_{1+j}$ el error de ese predictor hacia atrás: $U\perp H$ y $\|U\|^2=v_n$.

Ahora $\operatorname{span}\{X_1,\dots,X_{n+1}\}=H\oplus\operatorname{span}\{U\}$, una suma de subespacios ortogonales. La proyección sobre una suma ortogonal es la suma de las proyecciones:

$$
\hat X_{n+2}=\underbrace{\sum_{j=1}^n\phi_{nj}X_{n+2-j}}_{\text{proyección sobre }H}+a\,U,\qquad a=\frac{\langle X_{n+2},U\rangle}{\|U\|^2}=\frac{\gamma(n+1)-\sum_j\phi_{nj}\gamma(n+1-j)}{v_n}.
$$

El coeficiente de $X_1$ en $\hat X_{n+2}$ es el de $aU$, es decir $a=\phi_{n+1,n+1}$, que es la fórmula [(10.2)](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#eq:st10-dl-a). Para los demás, $X_{1+k}$ aparece en $U$ con coeficiente $-\phi_{nk}$, y $X_{1+k}=X_{n+2-j}$ con $j=n+1-k$; luego el coeficiente de $X_{n+2-j}$ es $\phi_{nj}-a\,\phi_{n,n+1-j}$. Por último, el error de la proyección sobre $H\oplus\operatorname{span}\{U\}$ es el de la proyección sobre $H$ menos lo que aporta $aU$ (Pitágoras): $v_{n+1}=v_n-a^2\|U\|^2=v_n(1-a^2)$. Y $a$ es la parcial del cap. 3: la correlación entre $X_{n+2}$ y $X_1$ una vez quitado el efecto de los valores intermedios. $\blacksquare$

∎

*Diagrama: **El paso de Durbin-Levinson y su geometría.** A la izquierda, el ciclo de cuatro pasos: el numerador, la parcial $a=c/v_n$, el resto de la fila $\phi_{n+1,j}=\phi_{nj}-a\,\phi_{n,n+1-j}$ y el error $v_{n+1}=v_n(1-a^2)$. A la derecha, la geometría: el error $v_n$ se reparte, por Pitágoras, en lo que aporta el valor más lejano, $a^2v_n$, y lo que queda, $v_{n+1}$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-3))

Tres consecuencias. La recursión cuesta del orden de $n^2$ y entrega **todos** los órdenes y sus errores $\hat v_p$. Como $|a|<1$ cuando $v_n>0$, el error **nunca sube** con el orden: más retardos nunca predicen peor dentro de la muestra, y por eso un criterio de selección debe castigar la complejidad (sección 7). Y la diagonal de la tabla es la autocorrelación parcial, la regla de identificación del cap. 9.

**El AR(2) teórico.** Con $\phi=(0{,}5;\,0{,}3)$, la fila 1 es $0{,}7143$, la 2 es $(0{,}5;\,0{,}3)$ y las siguientes $(0{,}5;\,0{,}3;\,0;\dots)$: el numerador se anula y la recursión «se da cuenta» de que no hace falta más.

> **Laboratorio interactivo: Durbin-Levinson paso a paso: mira cómo cada orden reutiliza el anterior y produce la autocorrelación parcial**
>
> Eliges un proceso (un AR(2) y un MA(1) teóricos, un AR(2) simulado con 200 datos o la doble diferencia del logaritmo de la demanda) y avanzas de un orden a la vez. En cada paso ves el numerador, la parcial $a=\phi_{n+1,n+1}$, la fila nueva calculada de la anterior, con la cuenta de un coeficiente elegido por ti, y el error $v_n$. Antes de revelar, apuesta cuántos coeficientes de la fila 5 del AR(2) son distintos de cero. ¿En qué paso el numerador del AR(2) se vuelve cero? ¿Por qué el MA(1) nunca llega a cero? ¿Qué orden de la demanda tiene la parcial más grande después del 3, y cuánto baja el error ahí?
>
> La fila n se calcula de la anterior: φ_n,j = φ_n−1,j − a·φ_n−1,n−j con a = φ_n,n = (γ(n) − Σ φ_n−1,j γ(n−j)) / v_n−1. Los procesos teóricos tienen σ² = 1; el simulado usa la semilla elegida (2026 al inicio). La demanda usa los 227 datos de ∇∇₁₂ log.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-lab-1

**Con la demanda.** Sobre $w_t=\nabla\nabla_{12}\log y_t$ (227 datos: los 240 meses del cap. 9), sale $\hat\phi_{11}=-0{,}317$, $\hat\phi_{22}=-0{,}237$ y $\hat\phi_{33}=-0{,}208$, fuera de la banda $\pm0{,}130$, y el error baja de $1$ (en unidades de $\hat\gamma(0)$) a $0{,}900$; $0{,}849$ y $0{,}812$. La parcial del retardo 12, $-0{,}296$, es la última que sobresale (el error cae de $0{,}688$ a $0{,}628$): la firma del MA estacional del cap. 8, un AR de orden infinito. (`pacf` de `statsmodels`, con divisor $n-h$, da $-0{,}318$ y $-0{,}316$, las cifras del cap. 9.)

*Diagrama: **Lo que produce Durbin-Levinson sobre la demanda.** Izquierda: la parcial $\hat\phi_{nn}$ de $\nabla\nabla_{12}\log y_t$ para $n=1,\dots,14$, con la banda $\pm0{,}130$: sobresalen los retardos 1, 2, 3, 5, 11 y 12. Derecha: el error $\hat v_n/\hat\gamma(0)$, siempre decreciente.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-4))

## Mínimos cuadrados y máxima verosimilitud condicional

Yule-Walker iguala momentos. La otra manera, que viene de la regresión, es elegir los coeficientes que **hacen más pequeños los errores de predicción**. Un AR($p$) es una regresión de $x_t$ sobre sus $p$ retardos, $x_t=\sum_i\phi_ix_{t-i}+Z_t$ para $t=p+1,\dots,n$. El estimador de **mínimos cuadrados** (*least squares*) minimiza $S(\phi)=\sum_{t=p+1}^n\bigl(x_t-\sum_i\phi_ix_{t-i}\bigr)^2$ con las ecuaciones normales, $\hat\phi=(X^\top X)^{-1}X^\top y$ ([Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html), con la serie misma como regresor). Si hay media, se agrega una constante.

**Proposición 10.5** (mínimos cuadrados es máxima verosimilitud condicional). Sea $Z_t\sim\mathrm{N}(0,\sigma^2)$ independiente. La verosimilitud del AR($p$) **condicional** a los $p$ primeros valores es $L_c(\phi,\sigma^2)=(2\pi\sigma^2)^{-(n-p)/2}\exp\{-S(\phi)/(2\sigma^2)\}$. Se maximiza en el $\hat\phi$ que minimiza $S$ y en $\hat\sigma^2=S(\hat\phi)/(n-p)$.

**Demostración · [Proposición 10.5](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-mco-ml).** Dados $x_1,\dots,x_{t-1}$, el valor $x_t$ es normal de media $\sum_i\phi_ix_{t-i}$ y varianza $\sigma^2$, porque $Z_t$ es independiente del pasado. La densidad de $x_{p+1},\dots,x_n$ dados los $p$ primeros es el producto de estas densidades, con logaritmo $-\frac{n-p}2\ln(2\pi\sigma^2)-\frac1{2\sigma^2}S(\phi)$. Para $\sigma^2$ fijo, maximizar en $\phi$ es minimizar $S$; derivando en $\sigma^2$ sale $\hat\sigma^2=S/(n-p)$. $\blacksquare$

∎

Yule-Walker y mínimos cuadrados difieren solo en los bordes, un efecto de orden $1/n$: con el AR(2) simulado de la sección 1, $(0{,}378;\,0{,}309)$ y $(0{,}382;\,0{,}318)$.

**Con una parte MA.** La regresión desaparece: los residuos ya no son lineales en los coeficientes. Con $Z_t=0$ para $t\le p$ y los primeros valores dados, se define la recursión

$$
e_t(\phi,\theta)=x_t-\sum_{i=1}^p\phi_ix_{t-i}-\sum_{j=1}^q\theta_je_{t-j},\qquad t=p+1,\dots,n,\tag{10.4}
$$

y se minimiza la **suma de cuadrados condicional** (*conditional sum of squares*, CSS) $S=\sum e_t^2$. En un MA(1), $X_t=Z_t+\theta_1Z_{t-1}$, es $e_t=x_t-\theta_1e_{t-1}$: un error de arranque se multiplica por $-\theta_1$ cada paso y se olvida solo si $|\theta_1|<1$. La condicional necesita invertibilidad, y es aproximada porque supone cero el pasado anterior al primer dato.

$S$ no es cuadrática en $\theta_1$: se minimiza numéricamente (Newton, Nelder-Mead o el cuasi-Newton *Broyden-Fletcher-Goldfarb-Shanno*, BFGS) desde valores iniciales razonables (cero, Yule-Walker o el estimador de Hannan y Rissanen). Con 100 datos de un MA(1) con $\theta_1=0{,}6$ (semilla 2026), el estimador de momentos da $0{,}491$, la CSS $0{,}502$ y la verosimilitud exacta $0{,}511$ (error estándar $0{,}096$); la diferencia entre condicional y exacta crece cuando $|\theta_1|$ se acerca a 1.

## Máxima verosimilitud exacta: el algoritmo de innovaciones

La **verosimilitud exacta** (*exact likelihood*) usa todos los datos: para un proceso gaussiano de media cero, $x=(x_1,\dots,x_n)^\top$ es normal con matriz de covarianzas $\Gamma_n(\phi,\theta,\sigma^2)$ y

$$
L=(2\pi)^{-n/2}\,|\Gamma_n|^{-1/2}\exp\bigl(-\tfrac12\,x^\top\Gamma_n^{-1}x\bigr).
$$

Calcularla con $\Gamma_n$ cuesta del orden de $n^3$ por cada valor de los parámetros; la salida es factorizar la densidad con el pasado.

**Teorema 10.6** (la verosimilitud gaussiana es el producto de las densidades de las innovaciones). Sea $\{X_t\}$ gaussiano de media cero con $\Gamma_n$ invertible. Sean $\hat X_1=0$ y $\hat X_j=P_{j-1}X_j$ el mejor predictor lineal de $X_j$ dado $X_1,\dots,X_{j-1}$, y $v_{j-1}=E(X_j-\hat X_j)^2$. Entonces

$$
L=(2\pi)^{-n/2}\Bigl(\prod_{j=1}^nv_{j-1}\Bigr)^{-1/2}\exp\Bigl\{-\frac12\sum_{j=1}^n\frac{(X_j-\hat X_j)^2}{v_{j-1}}\Bigr\}.\tag{10.5}
$$

**Demostración · [Teorema 10.6](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-verosimilitud).** La densidad conjunta se factoriza con la regla de la cadena, $f(x_1,\dots,x_n)=\prod_{j=1}^nf(x_j\mid x_{j-1},\dots,x_1)$. El error $e_j=X_j-\hat X_j$ es ortogonal a $X_1,\dots,X_{j-1}$ por la caracterización de la proyección (cap. 3); como $(e_j,X_1,\dots,X_{j-1})$ es normal y $e_j$ no tiene correlación con el pasado, **es independiente de él**. Dado el pasado, $X_j=\hat X_j+e_j$ con $\hat X_j$ conocido y $e_j\sim\mathrm N(0,v_{j-1})$: $X_j\mid\text{pasado}\sim\mathrm N(\hat X_j,v_{j-1})$. Multiplicando estas $n$ densidades normales queda [(10.5)](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#eq:st10-ver). $\blacksquare$

∎

Falta producir rápido los $\hat X_j$ y los $v_{j-1}$. En un ARMA (autorregresivo y de medias móviles, cap. 5), $\hat X_j$ no depende de $\sigma^2$ y $v_{j-1}=\sigma^2r_{j-1}$ con $r_{j-1}$ función solo de $(\phi,\theta)$. Entonces $-2\ln L=n\ln(2\pi\sigma^2)+\sum\ln r_{j-1}+S/\sigma^2$, con $S=\sum(X_j-\hat X_j)^2/r_{j-1}$, y la varianza se **concentra**: $\hat\sigma^2=S/n$ y

$$
-2\ln L(\phi,\theta)=n\ln\bigl(2\pi S(\phi,\theta)/n\bigr)+\sum_{j=1}^n\ln r_{j-1}+n.\tag{10.6}
$$

Es la función que se minimiza en $(\phi,\theta)$.

El **algoritmo de innovaciones** (*innovations algorithm*) calcula $\hat X_j$ y $v_{j-1}$ con las **innovaciones** $U_j=X_j-\hat X_j$, ortogonales entre sí.

**Teorema 10.7** (algoritmo de innovaciones). Sea $\{X_t\}$ estacionario de media cero y autocovarianza $\gamma$. Entonces $\hat X_{n+1}=\sum_{j=1}^nc_{nj}\,(X_{n+1-j}-\hat X_{n+1-j})$, con $v_0=\gamma(0)$ y, para $n\ge1$,

$$
c_{n,n-k}=\frac1{v_k}\Bigl[\gamma(n-k)-\sum_{j=0}^{k-1}c_{k,k-j}\,c_{n,n-j}\,v_j\Bigr]\ (k=0,\dots,n-1),\qquad v_n=\gamma(0)-\sum_{j=0}^{n-1}c_{n,n-j}^2\,v_j .\tag{10.7}
$$

**Demostración · [Teorema 10.7](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-innov).** Las innovaciones $U_1,\dots,U_n$ generan el mismo espacio que $X_1,\dots,X_n$ y son ortogonales, con $\|U_{j+1}\|^2=v_j$. Por la proyección sobre una base ortogonal, $\hat X_{n+1}=\sum_{k=0}^{n-1}\frac{\langle X_{n+1},U_{k+1}\rangle}{v_k}U_{k+1}$, de modo que $c_{n,n-k}=\langle X_{n+1},U_{k+1}\rangle/v_k$. Para calcular el numerador se escribe $U_{k+1}=X_{k+1}-\sum_{j=0}^{k-1}c_{k,k-j}U_{j+1}$ y se toma el producto con $X_{n+1}$: $\langle X_{n+1},U_{k+1}\rangle=\gamma(n-k)-\sum_{j=0}^{k-1}c_{k,k-j}\langle X_{n+1},U_{j+1}\rangle=\gamma(n-k)-\sum_jc_{k,k-j}c_{n,n-j}v_j$. El error es $v_n=\|X_{n+1}\|^2-\|\hat X_{n+1}\|^2=\gamma(0)-\sum_jc_{n,n-j}^2v_j$ por Pitágoras. $\blacksquare$

∎

Con $n=1$: $c_{11}=\gamma(1)/\gamma(0)$ y $v_1=\gamma(0)-\gamma(1)^2/\gamma(0)$. La ventaja aparece con memoria corta: en un MA(1), $\gamma(h)=0$ para $h\ge2$ y la recursión se reduce a $c_{n1}=\gamma(1)/v_{n-1}$, $c_{nj}=0$ para $j\ge2$ y $v_n=\gamma(0)-\gamma(1)^2/v_{n-1}$: la verosimilitud entera cuesta del orden de $n$ operaciones, y algo parecido pasa en cualquier ARMA.

*Diagrama: **Las innovaciones de un MA(1) olvidan el arranque.** Izquierda: el error $v_n/\sigma^2$ para $\theta_1=0{,}5$, $0{,}9$ y $0{,}99$: arranca en $1+\theta_1^2$ y baja hacia $1$, más despacio cuanto más cerca de 1 está $|\theta_1|$ (con $0{,}5$ llega a $1{,}0002$ en cinco pasos; con $0{,}99$ sigue en $1{,}0155$ en cuarenta). Derecha: el coeficiente $c_{n1}$ sube hacia $\theta_1$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-5))

**Un ejemplo con tres datos.** MA(1) con $\theta_1=0{,}5$, $\sigma^2=1$ y $x=(1;\,-0{,}5;\,0{,}8)$: $\gamma(0)=1{,}25$, $\gamma(1)=0{,}5$, $v_0=1{,}25$, $v_1=1{,}05$ y $v_2=1{,}0119$. Las predicciones son $\hat x_1=0$, $\hat x_2=0{,}4$ y $\hat x_3=-0{,}4286$, y las innovaciones $1$, $-0{,}9$ y $1{,}2286$. Entonces $-2\ln L=3\ln2\pi+\sum\ln v+\sum e^2/v=5{,}514+0{,}284+3{,}063=8{,}860$, el número que da la densidad normal trivariada con la matriz $\Gamma_3$ (se comprueba con `scipy.stats.multivariate_normal`).

*Diagrama: **La verosimilitud exacta, por dentro.** Arriba, el bucle del optimizador: con los parámetros de prueba el algoritmo da predicciones y varianzas, se calcula $-2\ln L$ y se repite hasta que no mejora; entonces salen los estimadores y los errores estándar (la inversa del hessiano, *Hessian*: la matriz de las segundas derivadas de $\ln L$). Abajo, el ejemplo de los tres datos, con $-2\ln L=8{,}860$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-6))

**El paisaje de la verosimilitud.** Maximizar es subir una colina en el espacio de los parámetros, aquí $\theta$ y $\Theta$: sin la intervención de 2020 el máximo está en $(0{,}535;\,0{,}834)$, con una cresta que se alarga hacia $\Theta=1$; con ella, en $(0{,}541;\,0{,}758)$, y la región es más redonda. Un máximo pegado a la frontera $\Theta=1$ alerta de sobrediferenciación (caps. 7 y 8).

*Diagrama: **La verosimilitud del modelo de las líneas aéreas.** Contornos de las regiones de confianza del 68, 95 y 99 % (los niveles $2\Delta\ln L=2{,}30$; $5{,}99$ y $9{,}21$) para $(\theta,\Theta)$ con la demanda de 2005 a 2023. Izquierda, sin intervención; derecha, con las tres variables de intervención (sus efectos, fijos en el valor estimado).* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-9))

## La forma de espacio de estados y la estimación recursiva con el filtro de Kalman

El algoritmo de innovaciones pide las autocovarianzas para cada valor de los parámetros. Una formulación distinta da los mismos números más directamente: un **estado** oculto que se actualiza mes a mes. Sirve para ARMA, ARIMA (con diferencias) y SARIMA (con estacionalidad), con datos faltantes y para modelos de componentes.

**Definición 10.8** (modelo de espacio de estados). Un **modelo lineal gaussiano de espacio de estados** (*linear Gaussian state-space model*) tiene una ecuación de observación y otra de transición:

$$
y_t=M\alpha_t+\varepsilon_t,\ \ \varepsilon_t\sim\mathrm N(0,H);\qquad \alpha_{t+1}=T\alpha_t+R\eta_t,\ \ \eta_t\sim\mathrm N(0,Q),\tag{10.8}
$$

con $M$ la matriz de observación, los ruidos $\varepsilon_t$ y $\eta_t$ independientes entre sí y del pasado, y un estado inicial $\alpha_1\sim\mathrm N(a_1,P_1)$. El vector $\alpha_t$ es el **estado** (*state*), que no se observa; $y_t$ es lo que se mide.

Dos ejemplos. El **nivel local** (*local level*), $y_t=\mu_t+\varepsilon_t$ y $\mu_{t+1}=\mu_t+\eta_t$, tiene $\alpha_t=\mu_t$ y $M=T=R=1$: un paseo al azar observado con ruido. Un ARMA(1,1), $X_{t+1}=\phi X_t+Z_{t+1}+\theta_1Z_t$, usa el estado $\alpha_t=(X_t,\ \theta_1Z_t)^\top$:

$$
\alpha_{t+1}=\begin{pmatrix}\phi&1\\0&0\end{pmatrix}\alpha_t+\begin{pmatrix}1\\\theta_1\end{pmatrix}Z_{t+1},\qquad X_t=(1\ \ 0)\,\alpha_t,
$$

con $H=0$: la primera fila reconstruye $X_{t+1}$ y la segunda guarda $\theta_1Z_{t+1}$ para el paso siguiente. Un ARMA($p,q$) tiene estado de dimensión $\max(p,q+1)$; en un SARIMA se agregan los valores que las diferencias necesitan (27 componentes en `statsmodels` para las líneas aéreas).

El filtro de Kalman calcula la distribución del estado dado lo observado. Se necesita un hecho de la normal multivariante.

**Lema 10.9** (esperanza condicional de normales conjuntas). Sea $(X,Y)$ normal conjunta con medias $\mu_X,\mu_Y$ y matrices de covarianza $\Sigma_{XX},\Sigma_{XY},\Sigma_{YY}$, con $\Sigma_{YY}$ invertible. Entonces $X\mid Y=y$ es normal con

$$
E(X\mid Y=y)=\mu_X+\Sigma_{XY}\Sigma_{YY}^{-1}(y-\mu_Y),\qquad \operatorname{Var}(X\mid Y=y)=\Sigma_{XX}-\Sigma_{XY}\Sigma_{YY}^{-1}\Sigma_{YX}.
$$

**Demostración · [Lema 10.9](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-lema-normal).** Sea $W=X-\mu_X-\Sigma_{XY}\Sigma_{YY}^{-1}(Y-\mu_Y)$. Es combinación lineal de $(X,Y)$, así que $(W,Y)$ es normal conjunta. Su covarianza es $\operatorname{Cov}(W,Y)=\Sigma_{XY}-\Sigma_{XY}\Sigma_{YY}^{-1}\Sigma_{YY}=0$, y para normales conjuntas «sin correlación» significa «independientes»: $W$ es independiente de $Y$. Por tanto, dado $Y=y$, $X=W+\mu_X+\Sigma_{XY}\Sigma_{YY}^{-1}(y-\mu_Y)$ es normal con la media escrita y la varianza de $W$, que vale $\Sigma_{XX}-2\Sigma_{XY}\Sigma_{YY}^{-1}\Sigma_{YX}+\Sigma_{XY}\Sigma_{YY}^{-1}\Sigma_{YY}\Sigma_{YY}^{-1}\Sigma_{YX}=\Sigma_{XX}-\Sigma_{XY}\Sigma_{YY}^{-1}\Sigma_{YX}$. $\blacksquare$

∎

Con esto se demuestra el filtro. Se escribe $a_t=E(\alpha_t\mid y_1,\dots,y_{t-1})$ y $P_t=\operatorname{Var}(\alpha_t\mid y_1,\dots,y_{t-1})$ (lo que se sabe del estado **antes** de ver $y_t$), y $a_{t|t},P_{t|t}$ para lo que se sabe después.

**Teorema 10.10** (filtro de Kalman). En el modelo [(10.8)](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#eq:st10-ee), sea $v_t=y_t-Ma_t$ la **innovación** (*prediction error*) y $F_t=MP_tM^\top+H$ su varianza. Entonces

$$
a_{t|t}=a_t+K_tv_t,\quad P_{t|t}=P_t-K_tMP_t,\quad K_t=P_tM^\top F_t^{-1};\qquad a_{t+1}=Ta_{t|t},\quad P_{t+1}=TP_{t|t}T^\top+RQR^\top .\tag{10.9}
$$

Además, $v_t\sim\mathrm N(0,F_t)$ y las innovaciones son independientes entre sí.

**Demostración · [Teorema 10.10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#st10-kalman).** Por inducción. Para $t=1$ vale la hipótesis inicial $\alpha_1\sim\mathrm N(a_1,P_1)$. Supóngase que $\alpha_t\mid y_{1:t-1}\sim\mathrm N(a_t,P_t)$. Como $y_t=M\alpha_t+\varepsilon_t$ con $\varepsilon_t$ independiente, dado $y_{1:t-1}$ el par $(\alpha_t,y_t)$ es normal conjunto, con medias $(a_t,Ma_t)$, $\operatorname{Var}(\alpha_t)=P_t$, $\operatorname{Var}(y_t)=MP_tM^\top+H=F_t$ y $\operatorname{Cov}(\alpha_t,y_t)=P_tM^\top$. El lema da $\alpha_t\mid y_{1:t}\sim\mathrm N\bigl(a_t+P_tM^\top F_t^{-1}(y_t-Ma_t),\ P_t-P_tM^\top F_t^{-1}MP_t\bigr)$, que es la primera mitad de [(10.9)](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#eq:st10-kalman). Luego $\alpha_{t+1}=T\alpha_t+R\eta_t$ con $\eta_t$ independiente de todo lo anterior: es normal con media $Ta_{t|t}$ y varianza $TP_{t|t}T^\top+RQR^\top$. Finalmente, $v_t=y_t-Ma_t$ tiene media $0$ y varianza $F_t$ dado el pasado, y su distribución condicional no depende del pasado: son independientes. $\blacksquare$

∎

**La verosimilitud sale gratis.** Las $v_t\sim\mathrm N(0,F_t)$ son independientes, y su densidad conjunta es la verosimilitud:

$$
-2\ln L=\sum_{t=1}^n\Bigl(\ln2\pi+\ln F_t+\frac{v_t^2}{F_t}\Bigr).\tag{10.10}
$$

Es el teorema de las innovaciones, con $\hat y_t=Ma_t$: la $v_t$ de aquí es la innovación $U_t$ de la sección 4 y $F_t$ es el $v_{t-1}$ de allá. El filtro de Kalman es **un modo recursivo de calcular las mismas innovaciones**, válido para cualquier modelo de espacio de estados. Basta escribir el ARIMA o SARIMA en la forma [(10.8)](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#eq:st10-ee) y la verosimilitud exacta aparece; así lo hacen `ARIMA(...).fit()` y `SARIMAX` de `statsmodels` y `arima` de R. Con diferencias, el estado inicial no es estacionario y se usa una **inicialización difusa** (*diffuse initialization*: varianza inicial enorme): los primeros $d+Ds$ términos, 13 en las líneas aéreas, no entran a $\ln L$. Con 228 meses, la verosimilitud del modelo final usa $228-13=215$.

*Diagrama: **El ciclo del filtro de Kalman.** Predecir (la media se mueve con $T$ y la incertidumbre crece en $Q$), observar (la innovación $v$, su varianza $F$, la ganancia $K$) y corregir. Si el dato falta, no hay corrección y la incertidumbre sigue creciendo. Abajo, el ejemplo del nivel local con $H=Q=1$ y observaciones $2$; $3{,}5$; falta; $2$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-7))

**Para seguir con lápiz:** con $H=Q=1$, $a_{1|1}=y_1=2$ y $P_{1|1}=1$, el mes 2 da $P=2$, $F=3$, $v=1{,}5$, $K=2/3$ y $a_{2|2}=3$; el mes 3 no tiene dato y $P$ sube a $5/3$; en el mes 4, $K=8/11=0{,}727$: el filtro confía más en el dato cuanto menos sabe del estado.

**La conexión con el suavizamiento exponencial.** Si el dato nunca falta, $P_t$ converge a $\bar P$ con $\bar P=\bar PH/(\bar P+H)+Q$, es decir $\bar P=\bigl(Q+\sqrt{Q^2+4QH}\bigr)/2$, y la ganancia a $K=\bar P/(\bar P+H)$. Entonces $a_{t+1|t+1}=a_{t|t}+K(y_{t+1}-a_{t|t})$ **es la recursión del suavizamiento exponencial** del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html), con constante de suavizamiento $K$, y el nivel local es el IMA(1,1) con $\theta=1-K$. Con $Q=H$ sale $\bar P=1{,}618\,H$ (la razón áurea), $K=0{,}618$ y $\theta=0{,}382$.

> **Laboratorio interactivo: El filtro de Kalman paso a paso: predice, observa y corrige sobre una serie con meses faltantes y mira cómo se ensancha la incertidumbre en el hueco**
>
> Es el logaritmo de la demanda desestacionalizada (con los índices del cap. 2) de enero de 2019 a diciembre de 2023, con un nivel local. Mueves la razón $q=Q/H$, el inicio y la duración del hueco, y avanzas un mes a la vez por las tres fases con la media, la varianza, la innovación y la ganancia. Antes de revelar, apuesta qué le pasa a la banda del nivel dentro de un hueco de seis meses. ¿Cómo cambia la ganancia $K$ con $q$? ¿Qué pasa con la banda el primer mes después del hueco? ¿Con qué $q$ se maximiza la verosimilitud?
>
> Serie: logaritmo de la demanda mensual dividida por el índice estacional clásico (enero de 2019 a diciembre de 2023, 60 meses, el mes 0 es enero de 2019). Nivel local: y = μ + ε con varianza H = 0,0077², μ(t+1) = μ(t) + η con varianza Q = q·H. Arranque difuso: μ(0|0) = y(0), P(0|0) = H. Con «Paso a paso» el mes t pasa por tres fases: predecir (a, P), observar (v, F, K) y corregir (a_t|t, P_t|t).
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-lab-4

*Diagrama: **Kalman sobre la demanda.** El nivel local sobre el logaritmo de la demanda desestacionalizada, con seis meses sin dato (enero a junio de 2022) y $Q=H$. La banda del 95 % se ensancha dentro del hueco y se cierra al volver el dato; abajo, la desviación típica del nivel, estable en $0{,}79$ veces la del dato con datos y creciendo hasta $2{,}57$ al final del hueco.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-8))

La actualización de $a_{t|t}$ y $P_{t|t}$ es la inferencia bayesiana con previa y verosimilitud normales, que desarrolla [Estadística bayesiana](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html); aquí solo importa que produce $v_t$ y $F_t$ para la verosimilitud.

## Propiedades asintóticas y eficiencia de los estimadores

¿Qué tan cerca está $\hat\phi$ de $\phi$? Con muchos datos, los estimadores de un ARMA son aproximadamente normales alrededor del valor verdadero, y eso permite intervalos y pruebas.

**Teorema 10.11** (normalidad asintótica de los estimadores). Sea $\{X_t\}$ un AR($p$) causal con $Z_t\sim\mathrm{IID}(0,\sigma^2)$. El estimador de Yule-Walker, el de mínimos cuadrados y el de máxima verosimilitud cumplen $\sqrt n\,(\hat\phi-\phi)\xrightarrow{d}\mathrm N\bigl(0,\ \sigma^2\Gamma_p^{-1}\bigr)$. Para un ARMA causal e invertible, el de máxima verosimilitud cumple $\sqrt n\,(\hat\beta-\beta)\xrightarrow{d}\mathrm N\bigl(0,\ V(\beta)\bigr)$ con $V(\beta)$ la inversa de la matriz de información de Fisher por observación. Se enuncia sin demostrar.

La idea: el gradiente de la log-verosimilitud en el valor verdadero, $\sum_tZ_t\,\partial e_t/\partial\beta$, es una suma sin correlación con el pasado (una **diferencia de martingala**, *martingale difference*) a la que se aplica un teorema central del límite; la segunda derivada converge por ergodicidad (cap. 1). Para el AR(1) todo se calcula.

**Proposición 10.12** (la varianza asintótica de $\hat\phi$ en un AR(1)). En el AR(1) gaussiano, la información de Fisher de $\phi$ es $n\gamma(0)/\sigma^2=n/(1-\phi^2)$ y, por tanto, $\operatorname{Var}(\hat\phi)\approx(1-\phi^2)/n$.

Con la verosimilitud condicional, $\ell(\phi)=-\frac1{2\sigma^2}\sum_t(x_t-\phi x_{t-1})^2$ tiene derivada segunda $-\frac1{\sigma^2}\sum_tx_{t-1}^2$, de esperanza $-(n-1)\gamma(0)/\sigma^2$, y $\gamma(0)=\sigma^2/(1-\phi^2)$. Con $\phi=0{,}6$ y $n=200$ la desviación típica es $\sqrt{0{,}64/200}=0{,}0566$ (en 2 000 muestras simuladas, $0{,}058$). La varianza **baja** cuando $|\phi|$ sube hacia 1 (en la raíz unitaria, con la distribución de Dickey-Fuller del [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html), la tasa es $n$), y los intervalos salen de $\hat\phi_j\pm1{,}96\,\widehat{\mathrm{ee}}$.

**Cuando el ARMA se parece a un modelo más chico.** Para el ARMA(1,1) la varianza asintótica es

$$
\operatorname{Var}(\hat\phi)\approx\frac{(1-\phi^2)(1+\phi\theta_1)^2}{n(\phi+\theta_1)^2},\qquad \operatorname{Var}(\hat\theta_1)\approx\frac{(1-\theta_1^2)(1+\phi\theta_1)^2}{n(\phi+\theta_1)^2}.\tag{10.11}
$$

Explota cuando $\phi+\theta_1\to0$, la cancelación del cap. 5: con $\phi=0{,}5$ y $\theta_1=-0{,}4$, $n\operatorname{Var}(\hat\phi)=48$, y con 200 datos la desviación típica es $0{,}49$, mayor que el coeficiente. Un modelo casi redundante casi no identifica sus parámetros: otra razón para órdenes bajos.

**Eficiencia.** Los tres estimadores de un AR tienen el mismo límite, el mejor posible (la cota de Cramér-Rao, *Cramér-Rao bound*); con una parte MA, el de momentos pierde eficiencia y solo sirve de valor inicial. Pero «el mismo límite» es de muestras grandes: con pocos datos y una raíz cerca de la unidad, Yule-Walker se sesga hacia abajo (la autocorrelación muestral tiene sesgo de orden $-(1+3\phi)/n$). En 500 AR(1) simulados con $\phi=0{,}95$ y $n=30$, los sesgos medios fueron $-0{,}189$ (Yule-Walker), $-0{,}138$ (mínimos cuadrados) y $-0{,}127$ (máxima verosimilitud exacta); con $n=100$, $-0{,}056$; $-0{,}044$ y $-0{,}041$. El AR(1) exacto nunca llega a $|\hat\phi|=1$: se lo impide el término $-\ln(1-\phi^2)$ (ejercicio 6).

> **Laboratorio interactivo: Yule-Walker contra máxima verosimilitud: simula con semilla fija un AR(1) con φ cerca de 1 y mira qué estimador se sesga más con pocas observaciones**
>
> Simulas 400 muestras de un AR(1) con la semilla 2026 y estimas $\phi$ con Yule-Walker, con mínimos cuadrados y con la máxima verosimilitud exacta. Mueves $\phi$ y el tamaño $n$, y ves los tres histogramas, el sesgo y la raíz del error cuadrático medio de cada estimador junto a la desviación típica asintótica. Antes de revelar, apuesta cuál se sesga más con $\phi=0{,}95$ y $n=30$. ¿Cuánto se encoge el sesgo al pasar a $n=100$? ¿Con $\phi=0{,}5$ importa elegir el estimador? ¿Cuál es el efecto de acercarse a 1?
>
> Se simulan 400 muestras de un AR(1) con la semilla elegida y los mismos choques para cualquier φ; en cada una se estima φ con los tres métodos (mínimos cuadrados con constante; máxima verosimilitud exacta con media y varianza concentradas). La desviación típica asintótica es √((1 − φ²)/n).
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-lab-3

**El modelo final de la demanda.** Con los 228 meses de 2005–2023 y las tres variables de intervención $I^{(1)}$, $I^{(2)}$ e $I^{(3)}$ (indicadoras de abril, mayo y junio de 2020), la máxima verosimilitud exacta (por Kalman) da, en la convención $(1-\theta B)(1-\Theta B^{12})$ (`statsmodels` reporta `ma.L1` $=-\theta$ y `ma.S.L12` $=-\Theta$: el curso usa $\theta=-\theta_1$):

| parámetro | estimación | error estándar |
|---|---|---|
| $\theta$ | $0{,}541$ | $0{,}058$ |
| $\Theta$ | $0{,}758$ | $0{,}065$ |
| $\omega_1$ (abril de 2020, $-8{,}5\,\%$) | $-0{,}0889$ | $0{,}0129$ |
| $\omega_2$ (mayo, $-7{,}3\,\%$) | $-0{,}0758$ | $0{,}0357$ |
| $\omega_3$ (junio, $-2{,}2\,\%$) | $-0{,}0227$ | $0{,}0212$ |

Y $\hat\sigma=0{,}01168$. Los coeficientes MA están lejos de la frontera $1$. El efecto de junio no es significativo solo, pero los tres meses se conservan juntos: describen un solo choque. Sin las variables, $\hat\theta=0{,}535$ y $\hat\Theta=0{,}834$, con $\hat\sigma=0{,}01399$: un mes atípico altera el modelo de todos los demás. Los errores estándar salen del **producto externo de los gradientes** (*outer product of gradients*; `statsmodels`: $0{,}058$ y $0{,}065$) o del hessiano (R: $0{,}069$ y $0{,}061$); ninguno es «el verdadero».

## Criterios de selección: AIC de Akaike y BIC de Schwarz

Elegir el orden de mayor verosimilitud no sirve: más parámetros siempre ajustan mejor. Los criterios de información equilibran ajuste y complejidad.

**Definición 10.13** (AIC y BIC). Sea $\hat L$ el máximo de la verosimilitud de un modelo con $k$ parámetros estimados (los coeficientes, las variables de regresión y $\sigma^2$), calculada con $n$ observaciones. El **criterio de información de Akaike** (*Akaike information criterion*, AIC) y el **criterio de información bayesiano** o de Schwarz (*Bayesian information criterion*, BIC) son

$$
\mathrm{AIC}=-2\ln\hat L+2k,\qquad \mathrm{BIC}=-2\ln\hat L+k\ln n .\tag{10.12}
$$

Se elige el modelo de **menor** valor. Con $n$ chico se usa el AIC corregido (*corrected AIC*), $\mathrm{AIC}_c=\mathrm{AIC}+2k(k+1)/(n-k-1)$.

El primer término premia el ajuste y el segundo castiga cada parámetro: $2$ en el AIC y $\ln n$ en el BIC. Para $n\ge8$, $\ln n>2$: el BIC castiga más y prefiere modelos más chicos (con los 215 meses efectivos de la demanda, $\ln215=5{,}37$).

**Observación 10.14** (de dónde sale el 2k (la idea de Akaike)). Importa qué tan bien predice el modelo datos **nuevos** (una copia independiente de la serie). Pero $-2\ln\hat L$ usa los mismos datos para ajustar y evaluar, y es optimista. El teorema de Akaike (enunciado) dice que, si el modelo es aproximadamente correcto, la distancia es en promedio $2k$: un cociente de verosimilitudes de $k$ parámetros se parece a una $\chi^2_k$, de esperanza $k$, y esa ganancia aparece dos veces, al ajustar y al evaluar con datos nuevos.

El BIC viene de otra idea: aproxima el logaritmo de la verosimilitud marginal bayesiana (aproximación de Laplace). Es **consistente** (*consistent*: si el modelo verdadero está entre los candidatos, la probabilidad de elegirlo tiende a 1) y el AIC no (tiende a sobreajustar, *overfit*), pero el AIC es **eficiente** (*efficient*) para predecir cuando el verdadero no está entre los candidatos, lo habitual. Con 100 simulaciones por caso y una rejilla de $p,q$ de 0 a 3, estas son las veces que cada criterio acierta el orden verdadero o lo sobreajusta:

| verdadero | $n$ | acierta AIC | acierta BIC | sobreajusta AIC | sobreajusta BIC |
|---|---|---|---|---|---|
| AR(2), $\phi=(0{,}5;\,0{,}3)$ | 50 | 15 | 34 | 58 | 6 |
| AR(2), $\phi=(0{,}5;\,0{,}3)$ | 200 | 47 | 80 | 32 | 3 |
| AR(2), $\phi=(0{,}5;\,0{,}3)$ | 1000 | 61 | 97 | 24 | 3 |
| ARMA(1,1), $\phi=0{,}6$, $\theta_1=0{,}4$ | 50 | 5 | 17 | 65 | 12 |
| ARMA(1,1), $\phi=0{,}6$, $\theta_1=0{,}4$ | 200 | 32 | 69 | 46 | 2 |
| ARMA(1,1), $\phi=0{,}6$, $\theta_1=0{,}4$ | 1000 | 53 | 95 | 37 | 2 |

El BIC mejora con $n$ y llega a acertar casi siempre; el AIC se estanca en uno o dos órdenes de más. Con pocos datos los dos fallan: el AIC por exceso y el BIC por defecto.

> **Laboratorio interactivo: AIC y BIC sobre una rejilla de órdenes (p, q): mira cuál elige cada uno al cambiar el tamaño de la muestra**
>
> Simulas con la semilla 2026 un proceso verdadero (AR(2), ARMA(1,1), MA(1) o ruido blanco) y ajustas los 16 modelos con $p,q$ de 0 a 3 por suma de cuadrados condicional. Ves dos mapas, el de $\mathrm{AIC}-\min$ y el de $\mathrm{BIC}-\min$, con el modelo elegido marcado y el verdadero con un círculo punteado. Mueves el tamaño $n$ de 30 a 1 000 y pulsas «Repetir 40 veces» para ver con qué frecuencia acierta cada criterio. Antes de repetir, apuesta quién acierta más con $n=1\,000$. ¿Con cuántos datos empieza el BIC a elegir el modelo verdadero? ¿Quién sobreajusta más? ¿Qué eligen con ruido blanco?
>
> Cada modelo se ajusta por suma de cuadrados condicional, con las mismas n − 3 observaciones (k = p + q + 1 parámetros). Las filas son p (autorregresivo) y las columnas q (media móvil). «Acierta» es elegir exactamente (p, q) verdadero; «sobreajusta», un modelo que lo contiene con algún orden de más; «subajusta», cualquier otro.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-lab-2

**La regla práctica.** Una diferencia de menos de 2 puntos es un empate, y se prefiere el más sencillo. Solo se comparan modelos de la **misma serie** con **las mismas diferencias**: la verosimilitud de $\log y_t$ y la de $\nabla\log y_t$ son de variables distintas. Y no sustituyen al diagnóstico: eligen el mejor entre los candidatos, no garantizan que alguno sea bueno (cap. 11).

**La demanda.** Con 215 observaciones efectivas, el modelo final tiene $\ln\hat L=646{,}343$ y $k=6$: $\mathrm{AIC}=-1\,292{,}686+12=-1\,280{,}69$ y $\mathrm{BIC}=-1\,292{,}686+6\cdot5{,}371=-1\,260{,}46$. Sin la intervención ($k=3$) valen $-1\,205{,}23$ y $-1\,195{,}12$, y cambia la elección entre los modelos $(p,1,q)(0,1,1)_{12}$ con $p,q\le2$:

- **Sin intervención** ganan, por los dos criterios, el $(1,1,1)(0,1,1)_{12}$ (AIC $-1\,217{,}01$, BIC $-1\,203{,}53$). Es un espejismo: el residuo de abril de 2020 vale $-5{,}7$ desviaciones típicas y un parámetro autorregresivo de más lo absorbe. El atípico se disfraza de estructura.
- **Con intervención**, el BIC elige las líneas aéreas $(0,1,1)(0,1,1)_{12}$ ($-1\,260{,}46$) y el AIC prefiere por $0{,}34$ puntos el $(2,1,1)(0,1,1)_{12}$ ($-1\,281{,}03$ frente a $-1\,280{,}69$): un empate, y se queda el más simple.

*Diagrama: **Elegir el orden de la demanda.** Izquierda y centro: $\mathrm{AIC}-\min$ y $\mathrm{BIC}-\min$ para $p,q\in\{0,1,2\}$ con las tres variables de intervención. El AIC elige $(2,1,1)$ por $0{,}34$ puntos; el BIC, el modelo de las líneas aéreas. Derecha: la penalización por parámetro, $2$ para el AIC y $\ln n$ para el BIC; con $n=215$ el BIC cobra $2{,}7$ veces más.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html#10-diagrama-10))

Con los pasajeros del cap. 8 el resultado es limpio: las líneas aéreas tienen AIC $-483{,}39$ y BIC $-474{,}77$, mejores que los del $(1,1,1)(0,1,1)_{12}$ y el $(0,1,2)(0,1,1)_{12}$ (ejercicio 4).

### Práctica (en la terminal): Estima un AR(2) con Yule-Walker y con máxima verosimilitud, un ARMA(1,1) y el modelo final de la demanda, y compáralos con `arima` de R

Simulas un AR(2) y un ARMA(1,1) (semilla 2026), los estimas con `yule_walker` y con `ARIMA(...).fit()`, repites 300 veces un AR(1) con $\phi=0{,}97$ y 60 datos, y estimas el modelo final de la demanda con y sin la intervención. Trabaja en la carpeta `series` del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html), con el entorno activado; si llegas directo, créalos como dice el cap. 1.

```
# Windows
cd $HOME\series
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
cd ~/series
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

1. Guarda este programa como `estimacion.py`.

```
"""Cap. 10: Yule-Walker contra máxima verosimilitud, un ARMA(1,1) y el modelo final de la demanda.
Uso: python estimacion.py   (en la carpeta series, con el entorno activado; escribe estimacion.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import yule_walker
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.arima_process import arma_generate_sample
from statsmodels.tsa.statespace.sarimax import SARIMAX

from series import demanda

warnings.filterwarnings("ignore")
rng = np.random.default_rng(2026)

# 1. AR(2) con φ = (0,5; 0,3): Yule-Walker (rápido, solo AR) y máxima verosimilitud exacta (Kalman)
x = arma_generate_sample([1, -0.5, -0.3], [1], 300, distrvs=rng.normal, burnin=100)
phi_yw, sigma_yw = yule_walker(x, order=2, method="mle")      # divisor n, como en el curso
ml = ARIMA(x, order=(2, 0, 0), trend="c").fit()
print("AR(2) verdadero (0,5; 0,3)")
print("  Yule-Walker:", np.round(phi_yw, 3), " sigma:", round(float(sigma_yw), 3))
print("  Máx. verosimilitud:", np.round(ml.params[1:3], 3), " errores estándar:", np.round(ml.bse[1:3], 3), " AIC:", round(ml.aic, 1))

# 2. ARMA(1,1) con φ = 0,7 y θ₁ = 0,4 (statsmodels y el curso escriben 1 + θ₁B)
z = arma_generate_sample([1, -0.7], [1, 0.4], 300, distrvs=rng.normal, burnin=100)
m = ARIMA(z, order=(1, 0, 1), trend="c").fit()
print("\nARMA(1,1) verdadero (φ = 0,7; θ₁ = 0,4)")
print(m.summary().tables[1])

# 3. φ cerca de 1 con pocos datos: 300 muestras de 60 valores de un AR(1) con φ = 0,97
phi0, n, R = 0.97, 60, 300
est = []
for _ in range(R):
    w = arma_generate_sample([1, -phi0], [1], n, distrvs=rng.normal, burnin=100)
    est.append((yule_walker(w, order=1, method="mle")[0][0], ARIMA(w, order=(1, 0, 0), trend="c").fit().params[1]))
est = np.array(est)
print(f"\nAR(1) con φ = {phi0}, n = {n}, {R} muestras:")
for nombre, e in zip(("Yule-Walker", "Máx. verosimilitud"), est.T):
    print(f"  {nombre:<19} media {e.mean():.3f}  sesgo {e.mean() - phi0:+.3f}  raíz del error cuadrático medio {np.sqrt(((e - phi0) ** 2).mean()):.3f}")

# 4. El modelo final de la demanda (2005-2023): aerolíneas sobre el log, con tres variables de intervención
ly = np.log(demanda())[:228]
interv = pd.DataFrame({k: (ly.index == pd.Timestamp(f"2020-{mes:02d}-01")).astype(float)
                       for k, mes in (("abr20", 4), ("may20", 5), ("jun20", 6))}, index=ly.index)
sin = SARIMAX(ly, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)).fit(disp=False)
con = SARIMAX(ly, exog=interv, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)).fit(disp=False)
mas = SARIMAX(ly, exog=interv, order=(2, 1, 1), seasonal_order=(0, 1, 1, 12)).fit(disp=False)
print("\nDemanda 2005-2023 (228 meses; statsmodels escribe 1 + θB, el curso 1 − θB: θ = −ma.L1)")
for nombre, r in (("sin intervención", sin), ("con intervención", con), ("(2,1,1)(0,1,1) con intervención", mas)):
    print(f"  {nombre:<32} AIC {r.aic:9.2f}  BIC {r.bic:9.2f}  parámetros {len(r.params)}")
print(f"  modelo final: θ = {-con.params['ma.L1']:.3f} (e.e. {con.bse['ma.L1']:.3f}), Θ = {-con.params['ma.S.L12']:.3f} (e.e. {con.bse['ma.S.L12']:.3f}),"
      f" σ = {np.sqrt(con.params['sigma2']):.5f}")
print("  efectos en el log (abril, mayo, junio):", np.round(con.params[["abr20", "may20", "jun20"]].values, 4),
      " en %:", np.round(100 * (np.exp(con.params[["abr20", "may20", "jun20"]].values) - 1), 1))

fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
for e, nombre in zip(est.T, ("Yule-Walker", "Máx. verosimilitud")):
    ejes[0].hist(e, bins=25, alpha=0.55, label=f"{nombre} (media {e.mean():.3f})")
ejes[0].axvline(phi0, color="k", ls="--", label="φ verdadero")
ejes[0].set_title(f"AR(1), φ = {phi0}, n = {n}: estimaciones de φ")
ejes[0].legend(fontsize=8)
ejes[1].plot(con.resid.iloc[13:], lw=1)
ejes[1].set_title("residuos del modelo final (sin los 13 primeros)")
plt.tight_layout()
plt.savefig("estimacion.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python estimacion.py

# macOS y Linux
python3 estimacion.py
```

3. La misma práctica en R, solo con `stats`. Guárdala como `estimacion.R` y córrela con `Rscript estimacion.R` o, sin instalar nada, en webR (`https://webr.r-wasm.org/latest/`, gratis y sin registro). Los números cambian porque el generador de R no es el de NumPy.

```
# Cap. 10: Yule-Walker contra máxima verosimilitud, un ARMA(1,1) y el modelo final de la demanda (solo stats)
set.seed(2026)
# 1. AR(2) con phi = (0,5; 0,3)
x <- arima.sim(list(ar = c(0.5, 0.3)), n = 300)
cat("AR(2) verdadero (0,5; 0,3)\n")
yw <- ar.yw(x, aic = FALSE, order.max = 2)
cat("  Yule-Walker:", round(yw$ar, 3), " var.pred:", round(yw$var.pred, 3), "\n")
ml <- arima(x, order = c(2, 0, 0))
cat("  Max. verosimilitud:", round(coef(ml)[1:2], 3), " errores estandar:", round(sqrt(diag(ml$var.coef))[1:2], 3), " AIC:", round(AIC(ml), 1), "\n")

# 2. ARMA(1,1) con phi = 0,7 y theta = 0,4 (R escribe 1 + theta B, como statsmodels)
z <- arima.sim(list(ar = 0.7, ma = 0.4), n = 300)
print(arima(z, order = c(1, 0, 1)))

# 3. phi cerca de 1 con pocos datos
phi0 <- 0.97; n <- 60; R <- 300
est <- t(sapply(1:R, function(i) {
  w <- arima.sim(list(ar = phi0), n = n)
  ml <- suppressWarnings(try(coef(arima(w, order = c(1, 0, 0), method = "ML"))["ar1"], silent = TRUE))   # a veces no converge: se descarta
  c(ar.yw(w, aic = FALSE, order.max = 1)$ar, if (inherits(ml, "try-error")) NA else ml)
}))
est <- est[complete.cases(est), ]
cat(sprintf("\nAR(1) con phi = %.2f, n = %d, %d muestras en las que ambos convergen:\n", phi0, n, nrow(est)))
for (j in 1:2) cat(sprintf("  %-18s media %.3f  sesgo %+.3f\n", c("Yule-Walker", "Max. verosimilitud")[j], mean(est[, j]), mean(est[, j]) - phi0))

# 4. El modelo final de la demanda 2005-2023
d <- read.csv("https://aaramirez.github.io/mate-series-de-tiempo/datos/demanda.csv")
ly <- log(d$demanda[1:228])
interv <- cbind(abr20 = as.numeric(1:228 == 184), may20 = as.numeric(1:228 == 185), jun20 = as.numeric(1:228 == 186))
sin <- arima(ly, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12))
con <- arima(ly, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12), xreg = interv)
cat("\nsin intervencion: AIC", round(AIC(sin), 2), " con intervencion: AIC", round(AIC(con), 2), "\n")
print(con)
cat("theta =", round(-coef(con)["ma1"], 3), " Theta =", round(-coef(con)["sma1"], 3), " sigma =", round(sqrt(con$sigma2), 5), "\n")
png("estimacion_R.png", 800, 400)
par(mfrow = c(1, 2))
hist(est[, 1], main = "Yule-Walker", xlab = "phi estimado"); abline(v = phi0, lty = 2)
hist(est[, 2], main = "Max. verosimilitud", xlab = "phi estimado"); abline(v = phi0, lty = 2)
dev.off()
```

**Qué observar:** que en el AR(2) con 300 datos Yule-Walker y la máxima verosimilitud dan casi lo mismo ($(0{,}612;\ 0{,}181)$ y $(0{,}620;\ 0{,}184)$, a unos dos errores estándar de $(0{,}5;\ 0{,}3)$). Que con $\phi=0{,}97$ y 60 datos los dos se sesgan hacia abajo, Yule-Walker más: media $0{,}863$ contra $0{,}895$ (en R, $0{,}864$ y $0{,}898$). Que el ARMA(1,1) da $\hat\phi=0{,}665$ y $\hat\theta_1=0{,}442$. Y que en la demanda el AIC pasa de $-1\,205{,}23$ a $-1\,280{,}69$ con la intervención, con $\hat\theta=0{,}541$ y $\hat\Theta=0{,}758$; R da $0{,}542$ y $0{,}776$, porque $\Theta$ está en una región plana de la verosimilitud. Si `plt.show()` no abre ventana, mira `estimacion.png`.

**Dónde vive la estimación.** `statsmodels` (`ARIMA(...).fit()` y `SARIMAX`) maximiza la verosimilitud exacta con el filtro de Kalman; `pmdarima.auto_arima` y, en R, `forecast::auto.arima` automatizan la búsqueda con el $\mathrm{AIC}_c$.

## Ejercicios

**Ejercicio 10.1** ★☆☆. Con la doble diferencia de la demanda (los 240 meses del cap. 9), $r_1=-0{,}3166$ y $\hat\gamma(0)=0{,}000380$. Calcula el estimador de Yule-Walker de un AR(1), su $\hat\sigma^2$ y el intervalo aproximado del 95 % para $\phi$ con $n=227$.

**Pista.** Para $p=1$ el sistema es $\hat\gamma(0)\phi=\hat\gamma(1)$, y $\hat\sigma^2=\hat\gamma(0)(1-\hat\phi^2)$. El error estándar es $\sqrt{(1-\hat\phi^2)/n}$.

**Solución.** $\hat\phi=r_1=-0{,}3166$ y $\hat\sigma^2=0{,}000380\,(1-0{,}1002)=0{,}000342$. El error estándar es $\sqrt{0{,}8998/227}=0{,}063$ y el intervalo, $(-0{,}44;\,-0{,}19)$.

**Ejercicio 10.2** ★★☆. Con $\rho(1)=0{,}6$, $\rho(2)=0{,}5$ y $\rho(3)=0{,}4$, aplica Durbin-Levinson para obtener $\phi_{11}$, $\phi_{22}$, la fila $(\phi_{31},\phi_{32},\phi_{33})$ y los errores $v_1,v_2,v_3$ (en unidades de $\gamma(0)$).

**Pista.** $\phi_{22}=[\rho(2)-\phi_{11}\rho(1)]/v_1$ con $v_1=1-\phi_{11}^2$; después $\phi_{21}=\phi_{11}-\phi_{22}\phi_{11}$ y el paso siguiente usa la fila 2.

**Solución.** $\phi_{11}=0{,}6$, $v_1=0{,}64$; $\phi_{22}=(0{,}5-0{,}36)/0{,}64=0{,}2188$, $\phi_{21}=0{,}4688$, $v_2=0{,}6094$. El numerador siguiente es $0{,}4-0{,}4688\cdot0{,}5-0{,}2188\cdot0{,}6=0{,}0344$ y $\phi_{33}=0{,}0564$. La fila 3 es $(0{,}4564;\,0{,}1923;\,0{,}0564)$ y $v_3=0{,}6074$.

**Ejercicio 10.3** ★★☆. En el nivel local con $H=1$ y varianza del nivel $Q$, demuestra que en estado estable $\bar P^2-Q\bar P-Q=0$. ¿Para qué $Q$ la ganancia es $K=0{,}5$ y qué $\theta$ del IMA(1,1) corresponde?

**Pista.** En estado estable $\bar P=\bar P/(\bar P+1)+Q$; multiplica por $\bar P+1$. La ganancia es $K=\bar P/(\bar P+1)$.

**Solución.** $\bar P(\bar P+1)=\bar P+Q(\bar P+1)$ da $\bar P^2=Q\bar P+Q$. Con $K=0{,}5$, $\bar P=1$ y $1=2Q$: $Q=0{,}5$. Es el suavizamiento exponencial con $\alpha=0{,}5$, o sea $\theta=1-K=0{,}5$.

**Ejercicio 10.4** ★★☆. Para la demanda, el modelo sin intervención tiene $\ln\hat L=605{,}615$ ($k=3$) y el final $646{,}343$ ($k=6$), con $n=215$. Calcula el AIC y el BIC de cada uno y qué concluyen. Haz lo mismo con los pasajeros ($\ln\hat L=244{,}696$, $k=3$, 131 observaciones efectivas).

**Pista.** $\ln215=5{,}3706$ y $\ln131=4{,}8752$.

**Solución.** Sin intervención, AIC $=-1\,205{,}23$ y BIC $=-1\,195{,}12$; con ella, $-1\,280{,}69$ y $-1\,260{,}46$: las diferencias, $75{,}5$ y $65{,}3$, favorecen con claridad al modelo con intervención, que paga tres parámetros y los recupera con creces. Los pasajeros dan AIC $-483{,}39$ y BIC $-474{,}77$ (cap. 8).

**Ejercicio 10.5** ★★★. En un MA(1) con $|\theta_1|<1$ y $r_n=v_n/\sigma^2$, demuestra que $r_0=1+\theta_1^2$, $r_n=1+\theta_1^2-\theta_1^2/r_{n-1}$ y $r_n-1\le\theta_1^{2(n+1)}$, y calcula $r_3$ con $\theta_1=0{,}5$.

**Pista.** Con $d_n=r_n-1$ se tiene $d_n=\theta_1^2d_{n-1}/(1+d_{n-1})$; muestra por inducción que $d_n>0$.

**Solución.** $r_0=\gamma(0)/\sigma^2$ y $\gamma(1)^2=\theta_1^2\sigma^4$ dan la recursión. Restando 1, $d_n=\theta_1^2(r_{n-1}-1)/r_{n-1}=\theta_1^2d_{n-1}/(1+d_{n-1})$. Como $d_0=\theta_1^2>0$, por inducción $d_n>0$ y entonces $d_n\le\theta_1^2d_{n-1}$, luego $d_n\le\theta_1^{2(n+1)}\to0$. Con $\theta_1=0{,}5$: $r_0=1{,}25$, $r_1=1{,}05$, $r_2=1{,}0119$, $r_3=1{,}0029$.

**Ejercicio 10.6** ★★★. En un AR(1) gaussiano de media cero, $x_1\sim\mathrm N\bigl(0,\sigma^2/(1-\phi^2)\bigr)$. Escribe $-2\ln L$ exacta. ¿En qué difiere de la condicional y por qué la exacta nunca da $|\hat\phi|=1$?

**Pista.** Multiplica la densidad de $x_1$ por las condicionales de $x_2,\dots,x_n$ dado el valor anterior.

**Solución.** $-2\ln L=n\ln(2\pi\sigma^2)-\ln(1-\phi^2)+\frac1{\sigma^2}\bigl[(1-\phi^2)x_1^2+\sum_{t=2}^n(x_t-\phi x_{t-1})^2\bigr]$. La condicional solo tiene la suma. El término extra recoge el primer dato: cuando $\phi\to\pm1$, $-\ln(1-\phi^2)\to+\infty$, así que el mínimo no está en la frontera. La condicional no tiene esa barrera y puede dar $|\hat\phi|\ge1$.

**Ejercicio 10.7** ★★★. Con la demanda completa (`series.py`, los 240 meses del cap. 9), calcula $w=\nabla\nabla_{12}\log y_t$ y, con Durbin-Levinson, $\hat v_p$ para $p=0,\dots,14$. Con $n=227$, halla el $p$ que minimiza $n\ln\hat v_p+2p$ y el que minimiza $n\ln\hat v_p+p\ln n$. ¿Qué dice del modelo de las líneas aéreas?

**Pista.** El error es $\hat v_p=\hat\gamma(0)\prod_{k\le p}(1-\hat\phi_{kk}^2)$.

**Solución.** Los dos eligen $p=12$: $\mathrm{AIC}_{12}=-1\,869{,}6$ y $\mathrm{BIC}_{12}=-1\,828{,}5$ (el siguiente mejor del AIC es $-1\,869{,}4$, con $p=14$). El AR necesita 12 retardos porque imita la media móvil estacional, un AR infinito.

## Con la IA

### Prompt para la IA: Compara dos modelos de series de tiempo

```
Te paso, para dos modelos ajustados a la misma serie, los órdenes, las diferencias, las observaciones efectivas, $\ln\hat L$, el número de parámetros $k$ (con regresores y $\sigma^2$) y los errores estándar. Calcula el AIC y el BIC de cada uno y su diferencia, dime cuál elige cada criterio y si la diferencia pasa de 2; avisa si no se pueden comparar (distintas diferencias, serie u observaciones) y qué diagnóstico de residuos haría antes de quedarme con el ganador.
```

## La idea clave

Estimar es maximizar la verosimilitud. En un AR, Yule-Walker y mínimos cuadrados dan casi lo mismo (sistemas de Toeplitz que Durbin-Levinson resuelve reutilizando el orden anterior y de paso entrega la parcial); con una media móvil no hay forma cerrada y se maximiza numéricamente. La verosimilitud gaussiana exacta es el producto de las densidades de las innovaciones, y el filtro de Kalman las calcula recursivamente, con datos faltantes y diferencias de regalo. Los estimadores son asintóticamente normales (varianza $(1-\phi^2)/n$ en un AR(1)), pero con pocos datos y una raíz cerca de 1 Yule-Walker se sesga. El AIC ($2k$) y el BIC ($k\ln n$) comparan modelos de la misma serie; una diferencia menor que 2 es un empate y gana el más simple. Con la demanda, tres variables de intervención quitan el espejismo y el BIC elige las líneas aéreas, con $\hat\theta=0{,}541$ y $\hat\Theta=0{,}758$.

*Escribir el modelo en espacio de estados convierte la verosimilitud exacta en una recursión del filtro de Kalman.*

## Pruébate

### Pruébate

- **¿Por qué las ecuaciones de Yule-Walker son las de predicción?**
  Respuesta: Porque el AR($p$) es su propio mejor predictor con $p$ retardos: $\Gamma_p\phi=\gamma_p$ es el sistema de proyección del cap. 3 y $\sigma^2=\gamma(0)-\phi^\top\gamma_p$ es el error.
- **¿Qué da Durbin-Levinson que no da resolver el sistema de una vez?**
  Respuesta: Todos los órdenes, con costo de orden $n^2$; la diagonal es la autocorrelación parcial.
- **¿Por qué mínimos cuadrados es máxima verosimilitud condicional en un AR?**
  Respuesta: Porque, dados los $p$ primeros datos, maximizar la log-verosimilitud en $\phi$ es minimizar $S(\phi)$.
- **¿Qué factoriza la verosimilitud exacta?**
  Respuesta: La densidad conjunta en el producto de las condicionales de cada dato dado el pasado; en un proceso gaussiano cada una es $\mathrm N(\hat X_j,v_{j-1})$.
- **¿Qué relación hay entre el filtro de Kalman y las innovaciones?**
  Respuesta: Producen las mismas $v_t$ y $F_t$; el filtro, con una recursión sobre el estado que admite datos faltantes.
- **¿En qué difieren el AIC y el BIC?**
  Respuesta: En la penalización, $2k$ contra $k\ln n$: el BIC castiga más si $n\ge8$, es consistente y elige modelos más chicos; el AIC sobreajusta algo pero predice mejor si el verdadero no está entre los candidatos.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el estimador de Hannan y Rissanen y cómo da valores iniciales para un ARMA?
   Pista: busca «Hannan-Rissanen algorithm ARMA».
2. ¿Qué es la verosimilitud difusa exacta de Durbin y Koopman frente a usar una varianza inicial grande?
   Pista: busca «exact diffuse likelihood Durbin Koopman large initial variance».
3. ¿Qué diferencia hay entre el filtro y el suavizador de Kalman, y cuándo conviene cada uno?
   Pista: busca «Kalman filter versus smoother fixed-interval».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · de Hyndman y Athanasopoulos: el libro libre en línea; el repositorio tiene su fuente y el enlace a la versión web, en inglés
- [statsmodels: ARIMA](https://www.statsmodels.org/stable/generated/statsmodels.tsa.arima.model.ARIMA.html) · el ajuste por máxima verosimilitud con el filtro de Kalman
- [statsmodels: modelos de espacio de estados](https://www.statsmodels.org/stable/statespace.html) · el marco de espacio de estados con el filtro de Kalman, en inglés
- [R: arima](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/arima.html) · el ajuste de stats, con method = "ML", "CSS" o "CSS-ML"
- [Levinson recursion](https://en.wikipedia.org/wiki/Levinson_recursion) · la recursión de Durbin-Levinson, en inglés
- [Kalman filter](https://en.wikipedia.org/wiki/Kalman_filter) · el filtro y sus ecuaciones, en inglés
- [Akaike information criterion](https://en.wikipedia.org/wiki/Akaike_information_criterion) · el AIC y su justificación, en inglés
- [Bayesian information criterion](https://en.wikipedia.org/wiki/Bayesian_information_criterion) · el BIC, en inglés

---

# Diagnóstico y predicción

*El modelo de las líneas aéreas ajustado a la demanda de 2005 a 2023 sin tocar el atípico de abril de 2020 deja un residuo de −5,71 desviaciones típicas y una prueba de Ljung-Box que rechaza (Q(12) = 20,50, p = 0,025). Con tres variables de intervención (abril, mayo y junio de 2020) el residuo mayor mide −2,65 (noviembre de 2020) y la prueba ya no rechaza (Q(12) = 15,50, p = 0,115). Este capítulo cierra el ciclo de Box y Jenkins: **diagnostica** los residuos (correlograma, Box-Pierce y Ljung-Box, normalidad, atípicos, sobreajuste), calcula el predictor óptimo con el algoritmo de innovaciones, demuestra que el error a $h$ pasos tiene varianza $\sigma^2\sum_{j<h}\psi_j^2$ (que se estabiliza en un modelo estacionario y diverge en uno integrado), construye intervalos gaussianos y por remuestreo y **pronostica 2024**: los 12 meses reales caen dentro del intervalo del 95 % y el error porcentual medio es 1,28 %.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html) propuso para la demanda el modelo de las líneas aéreas sobre el logaritmo y el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) estimó sus coeficientes. Quedan los dos pasos que cierran el ciclo de Box y Jenkins: **diagnosticar** (¿el modelo explicó todo?) y **pronosticar**. Se usan los residuos y la proyección del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html), los pesos $\psi$ del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html), el ARIMA del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) y el modelo de las líneas aéreas del [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html) con su convención de signo: $\nabla\nabla_{12}\log y_t=(1-\theta B)(1-\Theta B^{12})Z_t$ con $\theta,\Theta>0$ (`statsmodels` y R reportan el signo contrario).

> **Imagínalo así.** Una mina se explota hasta que en los desechos ya no queda oro. Los **residuos** son los desechos del modelo: lo que queda de la serie después de quitarle todo lo que sabe predecir. Si todavía tienen un patrón, hay información sin aprovechar y el modelo debe cambiar; si son «puro polvo» (ruido blanco), agotó la veta y se puede pronosticar con él.

## Los residuos deben parecer ruido blanco

Con el modelo ajustado, el **residuo** (*residual*) de cada mes es el error de predicción a un paso: lo ocurrido menos lo que el modelo esperaba con los datos anteriores. Se divide entre su desviación típica para tener **residuos estandarizados** (*standardized residuals*) $\hat Z_t$. En un SARIMA con $d=1$ y $D=1$ las primeras $13$ observaciones se gastan en las diferencias y no dan residuos útiles: con los 228 meses de 2005 a 2023 quedan $n=215$ residuos.

La razón de pedirles ruido blanco es la ortogonalidad del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html): si el modelo es el verdadero, el error del mejor predictor a un paso es la innovación $Z_t$, sin correlación con el pasado. Si los residuos tienen autocorrelación, el pasado todavía sirve para predecirlos y el modelo está incompleto.

*Diagrama: **El diagnóstico dentro del ciclo de Box y Jenkins.** Identificar (cap. 9), estimar (cap. 10), diagnosticar y pronosticar; si el diagnóstico falla, se vuelve atrás. Abajo, las cuatro comprobaciones con lo que dieron en la demanda, sin y con intervención: Ljung-Box rechaza en un caso y no en el otro, Jarque-Bera pasa de 175,3 a 0,45, el residuo extremo de $-5{,}71$ (abril de 2020) a $-2{,}65$ (noviembre de 2020) desviaciones típicas, y un coeficiente de más mejora el AIC solo en $0{,}34$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-1))

Hay cuatro comprobaciones y ninguna basta sola:

1. **El gráfico de los residuos en el tiempo**: media cero, dispersión pareja, sin valores aislados y sin rachas.
2. **El correlograma de los residuos**, con las bandas $\pm1{,}96/\sqrt n$ del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html). Con $n=215$ la banda vale $\pm0{,}134$, y de cada 20 retardos se espera uno fuera por azar.
3. **Una prueba conjunta** de autocorrelación (la siguiente sección), porque mirar 24 barras una a una pierde de vista lo que suman.
4. **La normalidad**, los **atípicos** (que afectan los intervalos más que el pronóstico puntual) y el **sobreajuste** (*overfitting*: ¿sobra algún coeficiente?).

Con la demanda sin intervención, los residuos estandarizados muestran un solo problema, pero grande: abril de 2020.

*Diagrama: **Los residuos estandarizados de la demanda, sin y con intervención.** Arriba, el modelo de las líneas aéreas sin tocar el choque del confinamiento: el residuo de abril de 2020 vale $-5{,}71$, mayo y junio también se apartan. Abajo, con tres variables de intervención, ninguno pasa de $2{,}7$ en valor absoluto y el de abril de 2020 vale $0{,}77$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-2))

La autocorrelación de esos residuos es engañosa: solo el retardo 3 sale de la banda ($r_3=-0{,}161$), pero los primeros retardos ($r_1=0{,}095$, $r_2=-0{,}097$) suman más de lo que el azar permite. Eso lo mide la prueba conjunta.

*Diagrama: **Autocorrelación de los residuos.** Retardos 1 a 24 con la banda $\pm0{,}134$ ($n=215$). Sin intervención solo el retardo 3 sale, pero Ljung-Box con 12 retardos da $Q=20{,}50$ y rechaza. Con intervención asoman los retardos 5 ($r_5=-0{,}169$) y 23, lo esperable en 24 retardos, y $Q=15{,}50$ no rechaza.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-3))

Una advertencia: la banda $\pm1{,}96/\sqrt n$ vale para ruido blanco **observado**; en los residuos de un modelo **ajustado**, $\hat\rho_k$ tiene varianza menor que $1/n$ en los primeros retardos (se enuncia), de modo que la banda es algo holgada ahí.

## Contrastes de autocorrelación: Box-Pierce y Ljung-Box

Si los residuos fueran ruido blanco, la suma de sus primeras $h$ autocorrelaciones al cuadrado debería ser pequeña. Con $\hat\rho_k$ la autocorrelación muestral de los residuos y $n$ el número de residuos:

**Definición 11.1** (Box-Pierce y Ljung-Box). El **estadístico de Box-Pierce** (*Box-Pierce statistic*) con $h$ retardos es $Q_{BP}=n\sum_{k=1}^h\hat\rho_k^2$. El de **Ljung-Box** (*Ljung-Box statistic*) es

$$
Q_{LB}=n(n+2)\sum_{k=1}^h\frac{\hat\rho_k^2}{n-k}.\tag{11.1}
$$

La hipótesis nula es que los residuos son ruido blanco; se rechaza si $Q$ es grande.

**Teorema 11.2** (distribución de Ljung-Box (se enuncia)). Si los datos siguen un ARMA($p,q$) con innovaciones independientes de varianza finita y los coeficientes se estiman consistentemente, para $h$ fijo y $h>p+q$ ambos estadísticos tienen, cuando $n\to\infty$, la distribución $\chi^2$ con $h-p-q$ grados de libertad. En los modelos estacionales, $p+q$ cuenta también los coeficientes estacionales; los coeficientes de las variables de intervención no se cuentan.

Se rechaza con nivel $\alpha$ si $Q>\chi^2_{h-p-q,\,1-\alpha}$, o si el valor $p$ es menor que $\alpha$. Se resta $p+q$ porque los coeficientes se ajustaron justamente para anular $p+q$ combinaciones de las autocorrelaciones de los residuos (la demostración usa la normalidad asintótica del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) y no se da).

La corrección de Ljung y Box sale de un cálculo de media: para ruido blanco gaussiano, $E\,\hat\rho_k^{\,2}\approx(n-k)/[n(n+2)]<1/n$, así que $Q_{LB}$ tiene media cercana a $h$, como una $\chi^2_h$, mientras que $Q_{BP}$ queda algo por debajo.

**Con la demanda.** Los 12 primeros retardos de los residuos del modelo final dan $\sum_{k\le12}\hat\rho_k^2=0{,}0692$, de modo que $Q_{BP}=215\cdot0{,}0692=14{,}88$ y, con los pesos $(n-k)^{-1}$, $Q_{LB}=15{,}50$. Los grados de libertad son $12-2=10$ (los dos coeficientes MA) y el valor crítico del 5 % es $18{,}31$: no rechaza ($p=0{,}115$). Con 24 retardos, $Q_{LB}=32{,}32$ contra $33{,}92$ con 22 grados de libertad ($p=0{,}072$): tampoco. Sin intervención, $Q_{BP}=19{,}84$, $Q_{LB}=20{,}50>18{,}31$: rechaza con $p=0{,}025$.

*Diagrama: **La $\chi^2$ de Ljung-Box.** Densidad de la ji cuadrada con 10 grados de libertad, el valor crítico $18{,}31$ y los dos estadísticos de la demanda: el del modelo sin intervención ($20{,}50$, en la cola de rechazo, $p=0{,}025$) y el del modelo con intervención ($15{,}50$, fuera, $p=0{,}115$). A la derecha, los grados de libertad y los valores para $h=12$ y $h=24$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-4))

Dos detalles de uso. **Cuántos retardos**: $h=10$ en series sin estación y $h=2s$ (24 con datos mensuales) en las estacionales; con $h$ grande la prueba pierde potencia, y con $h$ chico no ve el retardo 12 (con $h=24$ el modelo sin intervención ya no rechaza: $p=0{,}101$). **Varias pruebas**: con el modelo final, $Q(6)=10{,}82$ da $p=0{,}029$ (4 grados de libertad), y $Q(12)$, $Q(18)$, $Q(24)$ y $Q(36)$ dan $0{,}115$; $0{,}196$; $0{,}072$ y $0{,}162$. De cinco pruebas una rechaza al 5 %, algo que ocurre por azar con probabilidad $1-0{,}95^5=23\,\%$ si fueran independientes: se anota, se mira el correlograma ($r_5=-0{,}169$ y $r_6=-0{,}131$ no tienen interpretación física) y se sigue. Con errores de regresión, la prueba de Durbin-Watson está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html).

### Lo que Ljung-Box detecta: quitar un término

La prueba sirve para algo más que aprobar: dice **qué falta**. Si al modelo de las líneas aéreas se le quita el MA estacional, la estación de la demanda queda en los residuos; si se le quita el MA regular, queda la dependencia de un mes con el siguiente.

*Diagrama: **Q(12) al quitarle términos al modelo.** Para cuatro casos (completo, sin $\theta$, sin $\Theta$, sin ninguno) y para dos versiones (sin intervención, con las tres variables), el estadístico de Ljung-Box con 12 retardos y su valor crítico: solo el modelo completo con intervención queda bajo la línea. Sin intervención, sin el MA regular $Q=35{,}73$; sin el MA estacional, $62{,}02$; sin los dos, $106{,}65$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-5))

> **Laboratorio interactivo: Quita un término al modelo y mira cómo Ljung-Box detecta lo que falta**
>
> Marcas o desmarcas el MA regular $\theta$ y el MA estacional $\Theta$, y eliges la intervención de 2020 (ninguna, solo abril, abril a junio). Ves los residuos, su autocorrelación con la banda y el estadístico de Ljung-Box con su valor $p$, junto con las doce combinaciones. Antes de quitar, apuesta qué término hace más falta. ¿Cuál lo hace saltar más? ¿Con cuál intervención deja de rechazar el modelo completo? ¿Qué le pasa al Jarque-Bera cuando se interviene?
>
> Los residuos son los de `statsmodels` al ajustar cada combinación con 2005-2023 (215 residuos, sin los 13 primeros). El laboratorio calcula en vivo la autocorrelación, el estadístico de Ljung-Box Q(h) = n(n+2)Σ r²_k/(n−k) y su valor p con la ji cuadrada de h − (coeficientes MA estimados) grados de libertad. Abajo, las doce combinaciones: tres columnas por caso (sin intervención, solo abril, abril a junio).
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-lab-2

Con la demanda sin intervención, quitar el MA regular sube $Q(12)$ de $20{,}50$ a $35{,}73$ ($p=0{,}0002$) y quitar el estacional, a $62{,}02$: el [cap. 8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html) mostró que la autocorrelación de la demanda diferenciada vive en los retardos 1, 11, 12 y 13, y cada término cubre su parte. Con solo abril intervenido el modelo completo queda en la frontera ($Q=17{,}63$, $p=0{,}062$): el choque duró tres meses y hay que tratarlos los tres.

## Otros contrastes: normalidad, atípicos y sobreajuste

**Normalidad.** Los intervalos gaussianos suponen innovaciones normales. La prueba de Jarque-Bera (*Jarque-Bera test*) compara la asimetría $S$ y la curtosis $K$ de los residuos con las de la normal ($S=0$, $K=3$):

$$
JB=\frac n6\Bigl(S^2+\frac{(K-3)^2}{4}\Bigr),\tag{11.2}
$$

que bajo la normal es aproximadamente $\chi^2_2$ (crítico del 5 %: $5{,}99$). Sin intervención, $S=-0{,}675$ y exceso de curtosis $4{,}213$: $JB=175{,}3$ ($p\approx0$), colas pesadas que son el atípico de abril. Con intervención, $S=0{,}100$, exceso $-0{,}100$ y $JB=0{,}45$ ($p=0{,}80$).

**Atípicos.** Un **atípico aditivo** (*additive outlier*, AO) es un dato que se mide mal o que sufre un golpe único sin que cambie el proceso de fondo: lo observado es $x_t=x^*_t+\omega\,\mathbf 1[t=\tau]$, con $x^*_t$ del modelo. Un **atípico innovacional** (*innovational outlier*) es una innovación grande que se propaga por el modelo; un **cambio de nivel** (*level shift*), un salto permanente. Un atípico no se borra: se **modela** con una **variable de intervención** (*intervention variable*), una indicadora que vale 1 en el mes afectado y 0 en los demás, y su coeficiente $\omega$ mide el efecto.

Lo notable de un atípico aditivo es el patrón que deja en los residuos.

**Proposición 11.3** (un atípico aditivo se reparte en los residuos con los pesos π). Sea $\{x^*_t\}$ un ARIMA invertible con $\pi(B)x^*_t=Z_t$ ($\pi_0=1$) y se observa $x_t=x^*_t+\omega\,\mathbf 1[t=\tau]$. Los residuos del modelo, calculados con el modelo verdadero, son $\hat Z_t=Z_t+\omega\,\pi_{t-\tau}$ (con $\pi_j=0$ si $j<0$): el atípico aparece completo en $t=\tau$ y de allí en adelante se reparte con los pesos $\pi_1,\pi_2,\dots$, que decaen.

**Demostración · [Proposición 11.3](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#st11-ao).** Por linealidad, $\hat Z_t=\pi(B)x_t=\pi(B)x^*_t+\omega\,\pi(B)\mathbf 1[\,\cdot=\tau]_t=Z_t+\omega\sum_j\pi_j\mathbf 1[t-j=\tau]=Z_t+\omega\pi_{t-\tau}$. $\blacksquare$

∎

En un ARIMA invertible los $\pi_j$ suman cero ([cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html)), de modo que lo que el atípico pone en $\tau$ lo quita, repartido, en los meses siguientes: un residuo muy grande seguido de otros más chicos y de signo contrario. Los $\pi$ del modelo sin intervención son $\pi_1=-0{,}465$, $\pi_2=-0{,}249$, $\pi_3=-0{,}133$, y en la demanda de 2020 hay tres atípicos seguidos (abril, mayo, junio) con efectos $-0{,}0889$, $-0{,}0758$ y $-0{,}0227$ en el logaritmo. Superponiendo los tres con la proposición, los residuos esperados de abril a julio son $-0{,}0889$; $-0{,}0345$; $+0{,}0347$ y $+0{,}0413$, y los observados sin intervención valen $-0{,}0816$; $-0{,}0319$; $+0{,}0311$ y $+0{,}0411$. El choque del confinamiento está completo en los residuos.

**La intervención.** El modelo con regresión es $\log y_t=\sum_{k=1}^{3}\omega_k\,I^{(k)}_t+N_t$, con $I^{(1)}$, $I^{(2)}$ e $I^{(3)}$ las indicadoras de abril, mayo y junio de 2020 y $N_t$ un SARIMA $(0,1,1)(0,1,1)_{12}$ (regresión con errores SARIMA, estimada con la verosimilitud del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html)). Se estiman $\hat\omega_1=-0{,}0889$, $\hat\omega_2=-0{,}0758$ y $\hat\omega_3=-0{,}0227$, que en porcentaje de la demanda son $-8{,}5\,\%$, $-7{,}3\,\%$ y $-2{,}2\,\%$. El de junio, con error estándar $0{,}0212$, no se distingue de cero por sí solo; se conserva porque los tres meses son un mismo suceso, el confinamiento. Los errores estándar de abril y mayo son $0{,}0129$ y $0{,}0357$.

|  | sin intervención | con las tres variables |
|---|---|---|
| $\hat\theta$ | $0{,}535$ | $0{,}541$ |
| $\hat\Theta$ | $0{,}834$ | $0{,}758$ |
| $\hat\sigma$ | $0{,}01399$ | $0{,}01168$ |
| AIC | $-1\,205{,}23$ | $-1\,280{,}69$ |
| residuo extremo | $-5{,}71$ (abril de 2020) | $-2{,}65$ (noviembre de 2020) |
| $Q(12)$, $p$ | $20{,}50$; $0{,}025$ | $15{,}50$; $0{,}115$ |
| Jarque-Bera | $175{,}3$ | $0{,}45$ |

El atípico infló $\hat\sigma$ en un 20 % (y con él todos los intervalos) y movió $\hat\Theta$ de $0{,}758$ a $0{,}834$, como si la estación fuera más fija. En el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) el AIC y el BIC prefirieron, sin intervención, el ARIMA $(1,1,1)(0,1,1)_{12}$ (AIC $-1\,217{,}01$): un coeficiente AR extra que solo disimula el atípico.

Una cautela: intervenir solo se justifica con una causa conocida (un confinamiento, un cambio de contador, una huelga) y se **documenta**; no se interviene un dato porque estorba. Y como la serie vuelve a su camino (un choque transitorio, [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html)), no hace falta variable de cambio de nivel.

**Sobreajuste.** El opuesto del defecto es el exceso: coeficientes que absorben azar. Se agregan de a uno al modelo con intervención y se mira si el nuevo es significativo y si el AIC mejora. Un AR(2) regular ($\hat\phi_1=0{,}278$, error estándar $0{,}124$; $\hat\phi_2=0{,}120$, $0{,}096$) baja el AIC de $-1\,280{,}69$ a $-1\,281{,}03$, apenas $0{,}34$ (el BIC prefiere el simple); un segundo MA regular ($0{,}039$, error $0{,}066$) o un AR estacional ($0{,}040$, $0{,}104$) empeoran el AIC ($-1\,278{,}92$ y $-1\,278{,}93$). Con diferencias menores de 2 se queda el simple.

## Predicción recursiva de un ARMA con el algoritmo de innovaciones

Con el modelo aprobado, se predice. El problema es el del [cap. 3](https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html): el mejor predictor lineal $P_nX_{n+1}$ es la proyección de $X_{n+1}$ sobre $\mathcal H_n=\operatorname{gen}\{X_1,\dots,X_n\}$ y su error es ortogonal a $\mathcal H_n$. Resolver las ecuaciones $\Gamma_n\phi_n=\gamma_n$ cuesta invertir una matriz de Toeplitz de orden $n$ cada vez que llega un dato; hay una forma recursiva que evita eso.

Es el **algoritmo de innovaciones** (*innovations algorithm*), que el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) enuncia y demuestra para calcular la verosimilitud. Con las innovaciones $U_j=X_j-\hat X_j$, errores de predicción a un paso y ortogonales entre sí, da $\hat X_{n+1}=\sum_{j=1}^nc_{n,j}\,(X_{n+1-j}-\hat X_{n+1-j})$ con error cuadrático $v_n$, sin invertir ninguna matriz: cada dato nuevo agrega una innovación y una fila de coeficientes $c_{n,j}$. Aquí solo importa su uso.

*Diagrama: **El algoritmo de innovaciones para predecir** (se demuestra en el [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html)). El ciclo: $v_0=\gamma(0)$; los $c_{n,n-k}$ con las innovaciones ya calculadas; $v_n$; la predicción a un paso; llega el dato nuevo y se repite. A la derecha, un MA(1) con $\theta_1=0{,}5$ y $\sigma^2=1$: $c_{n,1}$ pasa de $0{,}4$ a $0{,}4762$; $0{,}4941$; $0{,}4985$ y tiende a $0{,}5$, y $v_n$ de $1{,}25$ a $1{,}05$; $1{,}0119$; $1{,}0029$ y tiende a $1$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-6))

**Un ejemplo.** Para el MA(1) $X_t=Z_t+\theta_1Z_{t-1}$ con $\theta_1=0{,}5$ y $\sigma^2=1$ (el del cap. 10, con $+\theta_1$ como en el cap. 5; no es el $\theta$ de la demanda), $c_{n,1}$ pasa de $0{,}4$ a $0{,}4762$; $0{,}4941$ y $0{,}4985$, y $v_n$ de $1{,}25$ a $1{,}05$; $1{,}0119$ y $1{,}0029$; los $c_{n,j}$ con $j\ge2$ valen cero. Como $c_{n,1}\to\theta_1$ y $v_n\to\sigma^2$, el predictor converge al de la forma invertida del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html).

Para un ARMA $(p,q)$ se aplica el algoritmo al proceso transformado $W_t=X_t/\sigma$ si $t\le m=\max(p,q)$ y $W_t=\phi(B)X_t/\sigma$ si $t>m$. Resulta (se enuncia; el detalle está en Brockwell y Davis), para $n\ge m$, $\hat X_{n+1}=\phi_1X_n+\dots+\phi_pX_{n+1-p}+\sum_{j=1}^qc_{n,j}(X_{n+1-j}-\hat X_{n+1-j})$: la parte autorregresiva usa los datos y la de promedios móviles, las innovaciones. Para un ARIMA se hace sobre la serie diferenciada y se integra. `statsmodels` y R calculan las innovaciones con el filtro de Kalman del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html), que da lo mismo.

**La recursión del modelo de las líneas aéreas.** Con $w_t=\nabla\nabla_{12}x_t$ y $x_t=\log y_t$ sin el efecto de la intervención, el pronóstico a $h$ pasos sale de la ecuación del modelo con las innovaciones futuras iguales a cero y las pasadas iguales a los residuos:

$$
\hat x_{n+h}=\hat x_{n+h-1}+\hat x_{n+h-12}-\hat x_{n+h-13}-\theta\hat z_{n+h-1}-\Theta\hat z_{n+h-12}+\theta\Theta\hat z_{n+h-13},\tag{11.3}
$$

donde $\hat x_s=x_s$ para $s\le n$ y $\hat z_s=0$ para $s>n$. Para enero de 2024 ($h=1$, $n=$ diciembre de 2023): $\log y$ de diciembre de 2023 es $8{,}7440$, el de enero de 2023 es $8{,}7047$ y el de diciembre de 2022 es $8{,}7023$; los residuos de esos meses son $0{,}0031$; $-0{,}0176$ y $-0{,}0049$. Con $\theta=0{,}541$ y $\Theta=0{,}758$,

$$
\begin{aligned}\hat x_{n+1}&=8{,}7440+8{,}7047-8{,}7023-0{,}541\cdot0{,}0031\\&\quad-0{,}758\cdot(-0{,}0176)+0{,}541\cdot0{,}758\cdot(-0{,}0049)=8{,}7560,\end{aligned}
$$

y $e^{8{,}7560}=6\,349$ GWh. Es la cifra que da `statsmodels`. Para febrero se usa $\hat x_{n+1}$ como si fuera dato.

## Predicciones puntuales y el error de predicción a h pasos

Se predice a $h$ pasos con el mismo principio: la proyección de $X_{n+h}$ sobre el pasado. El error depende de los pesos $\psi$ del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html).

**Proposición 11.4** (predictor y error a h pasos de un proceso lineal causal). Sea $X_t=\sum_{j\ge0}\psi_jZ_{t-j}$ causal e invertible, con $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Entonces el mejor predictor lineal a $h$ pasos desde el tiempo $n$ (con todo el pasado) es

$$
P_nX_{n+h}=\sum_{j\ge h}\psi_jZ_{n+h-j},\tag{11.4}
$$

su error es $X_{n+h}-P_nX_{n+h}=\sum_{j=0}^{h-1}\psi_jZ_{n+h-j}$ y su varianza, $v(h)=\sigma^2\sum_{j=0}^{h-1}\psi_j^2$.

**Demostración · [Proposición 11.4](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#st11-pred-h).** Por invertibilidad, cada $Z_s$ con $s\le n$ pertenece al espacio generado por $X_s,X_{s-1},\dots$, es decir, al pasado $\mathcal H$. La suma $S=\sum_{j\ge h}\psi_jZ_{n+h-j}$ solo contiene innovaciones de tiempo $\le n$, luego está en $\mathcal H$. El error $E=X_{n+h}-S=\sum_{j<h}\psi_jZ_{n+h-j}$ solo contiene innovaciones de tiempo $n+1,\dots,n+h$, y como $Z_s\perp\mathcal H$ para $s>n$ (no tienen correlación con $Z_s$ del pasado ni, por tanto, con $\mathcal H$), $E\perp\mathcal H$. Por la caracterización de la proyección por ortogonalidad, $S=P_nX_{n+h}$. La varianza de $E$ es la de una suma de ruidos blancos sin correlación con pesos $\psi_j$: $\sigma^2\sum_{j<h}\psi_j^2$. $\blacksquare$

∎

Ahora se ve lo que dice el predictor sobre el futuro.

**Proposición 11.5** (el error de predicción crece con h). $v(h)$ es creciente en $h$. Si el proceso es estacionario (ARMA causal), $v(h)\uparrow\gamma(0)=\sigma^2\sum_j\psi_j^2<\infty$. Si es un ARIMA con $d\ge1$ y $\theta(1)\ne0$, $v(h)\to\infty$, y para $d=1$ $v(h)\sim\sigma^2c^2h$ con $c=\theta(1)/\phi(1)$.

**Demostración · [Proposición 11.5](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#st11-v-h).** $v(h+1)-v(h)=\sigma^2\psi_h^2\ge0$, luego $v$ crece. En el caso estacionario, $\sum\psi_j^2<\infty$ (los $\psi_j$ decaen geométricamente) y las sumas parciales tienden a $\gamma(0)/\sigma^2$ ([cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html)). En el integrado con $d=1$, la proposición sobre los pesos $\psi$ del [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) da $\psi_j\to c\ne0$; entonces $\psi_j^2\ge c^2/2$ para $j\ge J$ y la suma supera $(h-J)c^2/2\to\infty$; con más precisión, $\tfrac1h\sum_{j<h}\psi_j^2\to c^2$ (promedio de Cesàro). Con $d\ge2$ los $\psi_j$ crecen y diverge más rápido. $\blacksquare$

∎

Con la demanda, el modelo final tiene pesos $\psi_0=1$, $\psi_1=\dots=\psi_{11}=1-\theta=0{,}459$ y $\psi_{12}=(1-\theta)+(1-\Theta)=0{,}701$: cada innovación cambia el **nivel** de la serie en $0{,}459$ de su tamaño de manera permanente y, un año después, añade el cambio de la estación. Los $\psi$ no tienden a cero: suben en escalones, con una caída tras cada múltiplo de 12 ($0{,}701$ en $j=12$, $0{,}570$ de 13 a 23, $0{,}812$ en 24, $0{,}681$ de 25 a 35 y $0{,}923$ en 36): la serie no olvida. El error típico en el logaritmo es $\sigma\sqrt{\sum\psi_j^2}$, con $\hat\sigma=0{,}01168$:

$$
\begin{aligned}h=1&:\ 0{,}01168, & h=6&:\ 0{,}01673, & h=12&:\ 0{,}02127,\\ h=24&:\ 0{,}03173, & h=36&:\ 0{,}04233.\end{aligned}
$$

A 12 meses el error típico es $\sqrt{1+11\cdot0{,}459^2}=1{,}82$ veces el de un mes: no crece como la raíz de $h$ (que daría $3{,}5$) porque los $\psi$ son menores que 1.

*Diagrama: **Pesos ψ y error a $h$ pasos.** A la izquierda, los pesos $\psi_j$ del modelo final hasta $j=36$: $1$, luego $0{,}459$ (once veces), $0{,}701$ en $j=12$ y, en escalones, $0{,}812$ en 24 y $0{,}923$ en 36, con una caída tras cada múltiplo de 12 ($0{,}570$ de 13 a 23). A la derecha, el error típico del pronóstico en el logaritmo: el modelo integrado (rojo) crece sin tope, un AR(1) estacionario con $\phi=0{,}9$ y la misma $\sigma$ (verde) se estabiliza en $0{,}0268$, y el paseo al azar (gris) crece como $\sigma\sqrt h$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-7))

> **Laboratorio interactivo: Pronostica la demanda del año siguiente: mueve el horizonte y mira cómo el abanico de los intervalos se abre y, en un modelo estacionario, se estabiliza**
>
> Mueves el horizonte $h$ de 1 a 36 meses y ves el pronóstico del modelo final desde diciembre de 2023 con su abanico del 80 y del 95 %, la demanda real de 2024 y, debajo, el error típico $\sigma\sqrt{\sum\psi_j^2}$ junto al de un AR(1) estacionario (que mueves con $\phi$) y al del paseo al azar. Antes de moverlo, apuesta cuántas veces mayor es el error típico a 36 meses que a 1. ¿Hasta qué $\phi$ el AR(1) se estabiliza dentro de los 36 meses? ¿Qué meses reales de 2024 salen del intervalo del 80 %?
>
> El modelo es el final del curso: aerolíneas sobre el logaritmo con las tres variables de intervención de 2020, ajustado con 2005-2023. Arriba, el pronóstico desde diciembre de 2023 y su abanico hasta el horizonte h; abajo, el error típico σ·√(ψ₀² + … + ψ²_h−1). El AR(1) de comparación tiene la misma σ y muestra lo que pasa en un modelo estacionario.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-lab-1

**La escala original.** El modelo pronostica el logaritmo: $e^{\hat x}$ es la **mediana** de $Y_{n+h}$ y la media es $e^{\hat x+v/2}$. Con $v(12)=0{,}02127^2$ el factor es $1{,}0002$ y se pronostica con $e^{\hat x}$. Los intervalos, simétricos en el logaritmo, quedan un poco asimétricos en GWh.

Los pronósticos de 2024 son $6\,349$ GWh en enero, $7\,080$ en junio y $6\,470$ en diciembre; el año suma $80\,942$.

## Intervalos de predicción: gaussianos, de muestras grandes y por remuestreo

Un **intervalo de predicción** (*prediction interval*) contiene el valor **futuro** con una probabilidad dada; no es un intervalo de confianza de un parámetro. Hay tres maneras de construirlo.

**Gaussiano.** Si las innovaciones son normales, el error $E=\sum_{j<h}\psi_jZ_{n+h-j}$ es normal de media cero y varianza $v(h)$, y

$$
\hat x_{n+h}\ \pm\ z_{1-\alpha/2}\,\hat\sigma\Bigl(\sum_{j=0}^{h-1}\psi_j^2\Bigr)^{1/2}\tag{11.5}
$$

contiene $X_{n+h}$ con probabilidad exacta $1-\alpha$ (si los coeficientes fueran conocidos). Se calcula en el logaritmo y se exponencia. Con $z_{0{,}975}=1{,}960$ y $z_{0{,}90}=1{,}282$ salen los intervalos del 95 y del 80 %.

**De muestras grandes.** Los coeficientes y $\sigma$ son estimados. Con $n$ grande, sustituirlos en [(11.5)](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#eq:st11-ic) cambia la cobertura en un término de orden $1/n$ (la incertidumbre de los coeficientes, que la fórmula ignora). La fórmula es la misma, y cambia el argumento: vale aproximadamente aunque las innovaciones no sean normales, porque el error a $h$ pasos es una suma de innovaciones y se acerca a la normal por el teorema central del límite; falla a $h=1$, donde es una sola. Sin hipótesis de forma, Chebyshev da $P(|E|\ge k\sqrt{v})\le1/k^2$: para el 95 % hace falta $k=\sqrt{20}=4{,}47$, un intervalo $2{,}28$ veces más ancho que el gaussiano.

**Por remuestreo** (*bootstrap*). Cuando los residuos no son normales, se les deja decir cómo es su distribución:

1. Con el modelo ajustado se calculan los residuos $\hat Z_1,\dots,\hat Z_n$ y se centran (media cero).
2. Para cada réplica $b=1,\dots,B$ se sortean con reposición $Z^*_{n+1},\dots,Z^*_{n+H}$ de los residuos.
3. Se corre la recursión [(11.3)](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#eq:st11-rec) con esas innovaciones futuras y se obtiene una trayectoria $x^{*(b)}_{n+1},\dots,x^{*(b)}_{n+H}$.
4. El intervalo del $95\,\%$ a $h$ pasos va del cuantil $2{,}5\,\%$ al $97{,}5\,\%$ de $\{x^{*(b)}_{n+h}\}$.

Sale asimétrico si los residuos lo son. Esta versión trata los coeficientes como conocidos; una más completa los reestima en cada réplica y es más ancha.

*Diagrama: **Gaussiano frente a remuestreo con residuos asimétricos.** Un AR(1) con $\phi=0{,}7$, errores con cola larga a la derecha (asimetría de los residuos $1{,}31$), $n=200$ y semilla 2026. El histograma es la distribución verdadera del valor a un paso (40 000 simulaciones). El intervalo gaussiano (rojo) es simétrico y deja $0{,}1\,\%$ a la izquierda y $3{,}4\,\%$ a la derecha; el de remuestreo (verde) deja $3{,}2\,\%$ y $2{,}2\,\%$, y casi coincide con los cuantiles verdaderos.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-9))

> **Laboratorio interactivo: Abanico gaussiano contra remuestreo: con residuos asimétricos, compara los intervalos de predicción de los dos métodos**
>
> Simulas un AR(1) con errores que mezclan normal y exponencial centrada (la asimetría la mueves con $w$), estimas $\phi$ y construyes el intervalo del 95 % gaussiano y el de remuestreo con 2 000 réplicas; el laboratorio dibuja 6 000 futuros verdaderos y calcula cuánta probabilidad deja cada intervalo en cada cola. Con la demanda real, compara las dos bandas de 2024. ¿Con qué $w$ empieza a notarse la diferencia? ¿Cómo cambia al subir $h$? ¿Por qué con la demanda casi no se distinguen?
>
> Modo simulado: se genera un AR(1) de 200 datos con errores de varianza 1 que mezclan normal y exponencial centrada (w = 0, normales; w = 1, exponenciales, con asimetría 2), se estima φ por mínimos cuadrados y se construyen los dos intervalos del 95 % con la serie observada; luego se simulan 6 000 futuros verdaderos para ver cuánta probabilidad deja realmente cada uno en cada cola. Con la demanda, los residuos son casi normales y los dos intervalos casi coinciden.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-lab-4

Con la demanda, los residuos del modelo final son casi normales: el intervalo gaussiano del 95 % de enero de 2024 va de $6\,205$ a $6\,496$ GWh y el de remuestreo (4 000 réplicas, semilla 2026) de $6\,202$ a $6\,517$; en diciembre, de $6\,206$ a $6\,745$ y de $6\,198$ a $6\,757$. Los anchos relativos son $4{,}6\,\%$ y $5{,}0\,\%$ a un mes, y $8{,}3\,\%$ y $8{,}6\,\%$ a doce: que casi coincidan confirma que el supuesto gaussiano era razonable.

*Diagrama: **El abanico de 2024.** El modelo final, con datos hasta diciembre de 2023, pronostica los 12 meses de 2024 con bandas del 80 y del 95 %, que se abren de $4{,}6\,\%$ de ancho a un mes a $8{,}3\,\%$ a doce. Los puntos son la demanda real de 2024: los 12 caen dentro del 95 % y 10 dentro del 80 %; enero y junio (en rojo) quedan fuera del 80 %.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-8))

## Evaluar el pronóstico fuera de la muestra

Las medidas dentro de la muestra (residuos, AIC) premian el ajuste, no la predicción. Lo honesto es **reservar** datos que el modelo no ve (aquí, 2024) y comparar. Con $e_h=y_{n+h}-\hat y_{n+h}$ se usan el **error medio** (sesgo), el **error absoluto medio** (*mean absolute error*, MAE), la **raíz del error cuadrático medio** (*root mean squared error*, RMSE) y el **error porcentual absoluto medio** (*mean absolute percentage error*, MAPE), $\frac1H\sum|e_h|/y_{n+h}$, que no depende de la escala; además la **cobertura** (*coverage*) de los intervalos (la fracción de reales dentro del 95 % debe rondar el 95 %). Siempre se compara con un **pronóstico de referencia**, aquí el **ingenuo estacional** (*seasonal naive*: el mismo mes del año anterior): si el modelo no lo supera, no vale su complejidad.

**Con la demanda de 2024.** El modelo final, ajustado con 2005-2023, tiene MAPE de $1{,}28\,\%$; el ingenuo estacional, $2{,}41\,\%$. Los 12 meses reales caen dentro del 95 % y 10 dentro del 80 % (si el modelo fuera exacto se esperarían $11{,}4$ y $9{,}6$): ni estrechos ni anchos de más. Pero hay sesgo: el error (real menos pronóstico) es negativo en 11 de 12 meses. El año sumó $79\,958$ GWh frente a $80\,942$ pronosticados: el modelo extrapoló un crecimiento de $3{,}8\,\%$ sobre 2023 y el real fue de $2{,}5\,\%$. Pronosticar es extrapolar, y el modelo no puede saber que la tendencia se desaceleró.

Sin intervención el pronóstico puntual es casi igual (MAPE $1{,}19\,\%$) y lo que cambia es el ancho: $5{,}5\,\%$ a un mes y $10{,}1\,\%$ a doce contra $4{,}6\,\%$ y $8{,}3\,\%$. El atípico no daña el punto, infla el intervalo un 20 %.

**El origen móvil.** Un año reservado es una sola prueba. El **origen móvil** (*rolling forecast origin*) la repite: en cada origen se reestima el modelo con los datos anteriores, se pronostican $H$ meses y se comparan con lo ocurrido; luego el origen avanza. Nunca se usa el futuro para ajustar, y se obtiene el error **por horizonte**.

*Diagrama: **Origen móvil con la demanda.** Trece orígenes, de enero de 2020 a enero de 2023 cada tres meses: cada fila ajusta con los datos hasta el mes anterior al origen (lila) y pronostica 12 meses desde el origen (verde). A la derecha, el MAPE por horizonte, promediado sobre los trece: $2{,}49\,\%$ a un mes, $1{,}29\,\%$ a seis y $1{,}70\,\%$ a doce.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-diagrama-10))

Con el modelo sin intervención reestimado en cada origen (en enero de 2020 todavía no existía el choque), el MAPE es $2{,}49\,\%$ a 1 mes, $1{,}29\,\%$ a 6 y $1{,}70\,\%$ a 12. El error no crece ordenadamente con el horizonte: el mes 1 carga con 2020 (el origen de abril de 2020 pronostica abril con un error de $8{,}5\,\%$; sin los dos primeros orígenes el MAPE a un mes baja a $2{,}08\,\%$) y con trece orígenes que se traslapan hay mucho azar. De los $13\times12=156$ pronósticos, $125$ ($80\,\%$) caen en el intervalo del 95 % y $95$ ($61\,\%$) en el del 80 %: los intervalos quedan cortos en una época turbulenta, porque el atípico de 2020 entra al entrenamiento y, por la diferencia estacional, se arrastra a los pronósticos de 2021 (con el origen de julio de 2020 solo 4 de 12 meses caen dentro del 95 %).

> **Laboratorio interactivo: Origen móvil: evalúa el pronóstico con una ventana que avanza y mira el error a 1, 6 y 12 meses**
>
> Mueves el origen de enero de 2020 a enero de 2023 y ves el pronóstico a 12 meses de ese origen con el error de cada mes, y debajo el MAPE por horizonte promediado con los orígenes usados hasta ese punto. Puedes dejar fuera los dos primeros orígenes (el choque) y resaltar un horizonte. Antes, apuesta a qué horizonte (1, 6 o 12 meses) será menor el error medio. ¿Crece el error con el horizonte? ¿Qué origen es el peor y por qué? ¿Cuánto baja el MAPE a un mes sin los orígenes de 2020?
>
> Hay 13 orígenes, de enero de 2020 a enero de 2023 cada tres meses. En cada uno se reestimó el modelo de las líneas aéreas **sin** intervención con los datos anteriores al origen (en enero de 2020 aún no había choque que intervenir) y se pronosticaron 12 meses. Al mover el origen, las barras de abajo promedian los orígenes del primero al elegido.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-lab-3

> **Laboratorio interactivo: Predice el próximo mes: escribe tu pronóstico de la demanda y compáralo con el del modelo y con el valor real**
>
> Eres el pronosticador de 2024: ves la demanda hasta el mes anterior, escribes tu cifra y recién entonces se revelan el pronóstico del modelo final con su intervalo del 95 %, el del ingenuo estacional y el valor real. Mes a mes se acumula un marcador de errores porcentuales. ¿Le ganas al ingenuo? ¿Y al modelo, que no vio ningún mes de 2024? ¿Qué meses dan más trabajo?
>
> Eres el pronosticador: ves la demanda hasta el mes anterior (los meses de 2024 que ya revelaste cuentan como conocidos), escribes tu cifra con el deslizador o el campo, y recién entonces ves el pronóstico del modelo final, el ingenuo estacional y el valor real. El modelo pronostica los 12 meses desde diciembre de 2023 sin ver 2024, así que a ti, desde el segundo mes, te favorece haber visto más datos: es una competencia desigual a propósito, para sentir qué cuesta cada mes de aviso.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#11-lab-5

> **En la práctica.** **Dónde vive el pronóstico.** Los operadores de sistemas eléctricos pronostican la carga con ARIMA estacionales, suavizamiento exponencial y aprendizaje automático, y evalúan con origen móvil; los de telecomunicaciones, el tráfico de la red para dimensionar enlaces; los centros de contacto, las llamadas de la próxima media hora. En Python, `statsmodels` da `get_forecast` y `acorr_ljungbox`; en R, `forecast` (`checkresiduals`) y `fable`; X-13ARIMA-SEATS, de la desestacionalización oficial, ajusta regresiones con errores ARIMA e intervenciones como las de este capítulo.

### Práctica (en la terminal): Diagnostica el modelo final de la demanda y pronostica 12 meses contra los datos reservados (Python y R)

Vas a ajustar el modelo de las líneas aéreas a la demanda de 2005 a 2023 sin y con las tres variables de intervención, medir Ljung-Box y Jarque-Bera de cada uno y pronosticar 2024 con intervalos del 95 y del 80 %, contando cuántos meses reales caen dentro. Trabaja en la carpeta `series` del [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1 y descarga `series.py`.

```
# Windows
cd $HOME\series
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py

# macOS y Linux
cd ~/series
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-series-de-tiempo/datos/series.py
```

1. Guarda este programa como `diagnostico_pronostico.py`.

```
"""Cap. 11: diagnosticar el modelo final de la demanda y pronosticar 2024 contra los datos reservados.
Uso: python diagnostico_pronostico.py   (en la carpeta series, con el entorno activado; escribe diagnostico_pronostico.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.graphics.tsaplots import plot_acf
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.statespace.sarimax import SARIMAX

from series import entrenamiento_y_prueba

warnings.filterwarnings("ignore")
entrena, prueba = entrenamiento_y_prueba()          # 2005-2023 (228 meses) y 2024 (12 meses), en GWh
ly = np.log(entrena)

# las tres variables de intervención: abril, mayo y junio de 2020 (atípicos aditivos en el logaritmo)
X = pd.DataFrame(0.0, index=ly.index, columns=["abr20", "may20", "jun20"])
for col, mes in zip(X.columns, ["2020-04-01", "2020-05-01", "2020-06-01"]):
    X.loc[pd.Timestamp(mes), col] = 1.0

modelos = {}
for nombre, exog in (("sin intervención", None), ("con intervención", X)):
    m = SARIMAX(ly, exog=exog, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)).fit(disp=False)
    modelos[nombre] = m
    res = m.resid.iloc[13:]                           # las primeras 13 (1 + 12 diferencias) no cuentan
    z = (res - res.mean()) / res.std()
    lb = acorr_ljungbox(res, lags=[12, 24], model_df=2)  # 2 coeficientes MA estimados
    jb = stats.jarque_bera(res)
    print(f"\n== {nombre} ==")
    print(f"θ = {-m.params['ma.L1']:.3f}  Θ = {-m.params['ma.S.L12']:.3f}  σ = {np.sqrt(m.params['sigma2']):.5f}  AIC = {m.aic:.2f}")
    print(f"residuos: {len(res)}  mínimo estandarizado {z.min():.2f} en {z.idxmin():%Y-%m}")
    print(f"Ljung-Box Q(12) = {lb.lb_stat.iloc[0]:.2f} (p = {lb.lb_pvalue.iloc[0]:.3f})   Q(24) = {lb.lb_stat.iloc[1]:.2f} (p = {lb.lb_pvalue.iloc[1]:.3f})")
    print(f"Jarque-Bera = {jb.statistic:.2f} (p = {jb.pvalue:.3f})")

# pronóstico de 2024 con el modelo final (las tres variables valen 0 en 2024)
m = modelos["con intervención"]
fc = m.get_forecast(12, exog=pd.DataFrame(0.0, index=prueba.index, columns=X.columns))
mu = np.exp(fc.predicted_mean)
ic95 = np.exp(fc.conf_int(alpha=0.05))
ic80 = np.exp(fc.conf_int(alpha=0.20))
tabla = pd.DataFrame({"pronóstico": mu.values, "inf 95": ic95.iloc[:, 0].values, "sup 95": ic95.iloc[:, 1].values,
                      "real": prueba.values}, index=prueba.index.strftime("%Y-%m")).round(0).astype(int)
tabla["dentro 95 %"] = (tabla["real"] >= tabla["inf 95"]) & (tabla["real"] <= tabla["sup 95"])
print("\n", tabla.to_string())
d95 = int(tabla["dentro 95 %"].sum())
d80 = int(((prueba.values >= ic80.iloc[:, 0].values) & (prueba.values <= ic80.iloc[:, 1].values)).sum())
mape = 100 * np.mean(np.abs(prueba.values - mu.values) / prueba.values)
print(f"\ndentro del 95 %: {d95} de 12; dentro del 80 %: {d80} de 12; MAPE = {mape:.2f} %")
print(f"total 2024: pronóstico {mu.sum():.0f} GWh, real {prueba.sum():.0f} GWh")

fig, ejes = plt.subplots(1, 3, figsize=(15, 4.2))
res = m.resid.iloc[13:]
ejes[0].plot(res.index, (res - res.mean()) / res.std(), lw=1)
ejes[0].axhline(0, c="gray", lw=0.8)
ejes[0].set_title("residuos estandarizados (modelo final)")
plot_acf(res, lags=24, ax=ejes[1], zero=False, title="autocorrelación de los residuos")
hist = entrena["2022":]
ejes[2].plot(hist.index, hist.values, c="black", lw=1.2, label="observado")
ejes[2].plot(prueba.index, mu.values, c="tab:green", lw=2, label="pronóstico")
ejes[2].fill_between(prueba.index, ic95.iloc[:, 0], ic95.iloc[:, 1], color="tab:green", alpha=0.2, label="95 %")
ejes[2].fill_between(prueba.index, ic80.iloc[:, 0], ic80.iloc[:, 1], color="tab:green", alpha=0.3, label="80 %")
ejes[2].scatter(prueba.index, prueba.values, c="black", s=14, zorder=3, label="real 2024")
ejes[2].set_title("pronóstico de 2024 (GWh)")
ejes[2].legend()
plt.tight_layout()
plt.savefig("diagnostico_pronostico.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python diagnostico_pronostico.py

# macOS y Linux
python3 diagnostico_pronostico.py
```

3. La misma práctica en R, con `stats` (no necesita paquetes). Guarda este programa como `diagnostico_pronostico.R`. Se corre con R instalado (`Rscript diagnostico_pronostico.R`) o, sin instalar nada, en la consola de webR, en `https://webr.r-wasm.org/latest/` (gratis y sin registro); funciona en webR con `stats`, y el paquete `forecast` (`checkresiduals`, `forecast`) da lo mismo con menos líneas si lo tienes. R estima con otro método (mínimos cuadrados condicionales y luego máxima verosimilitud) y los números salen un poco distintos.

```
# Cap. 11: diagnosticar el modelo final de la demanda y pronosticar 2024 (solo stats; no necesita paquetes)
d <- read.csv("https://aaramirez.github.io/mate-series-de-tiempo/datos/demanda.csv")
y <- ts(d$demanda, start = c(2005, 1), frequency = 12)
entrena <- window(y, end = c(2023, 12))      # 228 meses; 2024 queda reservado
prueba <- window(y, start = c(2024, 1))
ly <- log(entrena)

# tres variables de intervención: abril, mayo y junio de 2020
X <- matrix(0, nrow = length(ly), ncol = 3, dimnames = list(NULL, c("abr20", "may20", "jun20")))
pos <- (2020 - 2005) * 12 + c(4, 5, 6)
for (k in 1:3) X[pos[k], k] <- 1

diagnostico <- function(fit) {
  r <- residuals(fit)[-(1:13)]                 # las primeras 13 no cuentan
  z <- (r - mean(r)) / sd(r)
  cat(sprintf("ma1 = %.3f  sma1 = %.3f  sigma = %.5f  aic = %.2f\n", coef(fit)["ma1"], coef(fit)["sma1"], sqrt(fit$sigma2), AIC(fit)))
  cat(sprintf("residuo estandarizado mínimo %.2f\n", min(z)))
  for (h in c(12, 24)) {
    lb <- Box.test(r, h, "Ljung-Box", fitdf = 2)
    cat(sprintf("Ljung-Box Q(%d) = %.2f (p = %.3f)\n", h, lb$statistic, lb$p.value))
  }
}
f0 <- arima(ly, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12))
f1 <- arima(ly, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12), xreg = X)
cat("== sin intervención ==\n"); diagnostico(f0)
cat("== con intervención ==\n"); diagnostico(f1)

# pronóstico de 2024 con el modelo final
p <- predict(f1, n.ahead = 12, newxreg = matrix(0, 12, 3, dimnames = list(NULL, colnames(X))))
mu <- exp(p$pred)
inf95 <- exp(p$pred - 1.96 * p$se); sup95 <- exp(p$pred + 1.96 * p$se)
inf80 <- exp(p$pred - 1.2816 * p$se); sup80 <- exp(p$pred + 1.2816 * p$se)
tabla <- data.frame(mes = 1:12, pronostico = round(mu), inf95 = round(inf95), sup95 = round(sup95), real = as.numeric(prueba))
tabla$dentro95 <- tabla$real >= tabla$inf95 & tabla$real <= tabla$sup95
print(tabla)
cat(sprintf("dentro del 95 %%: %d de 12; dentro del 80 %%: %d de 12; MAPE = %.2f %%\n", sum(tabla$dentro95),
            sum(tabla$real >= inf80 & tabla$real <= sup80), 100 * mean(abs(tabla$real - mu) / tabla$real)))
cat(sprintf("total 2024: pronóstico %.0f GWh, real %.0f GWh\n", sum(mu), sum(prueba)))

par(mfrow = c(1, 2))
r <- residuals(f1)[-(1:13)]
acf(r, lag.max = 24, main = "autocorrelación de los residuos")
plot(window(y, start = c(2022, 1)), ylim = range(c(inf95, sup95, window(y, start = c(2022, 1)))), main = "pronóstico de 2024 (GWh)", ylab = "GWh")
polygon(c(time(mu), rev(time(mu))), c(inf95, rev(sup95)), col = rgb(0, 0.6, 0, 0.2), border = NA)
polygon(c(time(mu), rev(time(mu))), c(inf80, rev(sup80)), col = rgb(0, 0.6, 0, 0.3), border = NA)
lines(mu, col = "darkgreen", lwd = 2)
points(prueba, pch = 16)
# Con el paquete forecast (si lo tienes): checkresiduals(Arima(ly, order = c(0,1,1), seasonal = c(0,1,1), xreg = X)); forecast(...)
```

**Qué observar:** que sin intervención el menor residuo estandarizado es $-5{,}71$ en abril de 2020, $Q(12)=20{,}50$ ($p=0{,}025$) y Jarque-Bera $175{,}26$; que con las tres variables el residuo extremo es $-2{,}65$ (noviembre de 2020), $Q(12)=15{,}50$ ($p=0{,}115$), $Q(24)=32{,}32$, Jarque-Bera $0{,}45$, $\hat\theta=0{,}541$, $\hat\Theta=0{,}758$ y $\hat\sigma=0{,}01168$; que el pronóstico de enero de 2024 es $6\,349$ GWh (intervalo de $6\,205$ a $6\,496$) contra $6\,220$ reales; que **los 12 meses reales caen dentro del 95 %**, 10 dentro del 80 % y el MAPE es $1{,}28\,\%$; y que el año real suma $79\,958$ GWh contra $80\,942$ pronosticados. En R, con `arima`, salen $Q(12)=15{,}86$ ($p=0{,}104$), 12 de 12 dentro del 95 % y MAPE $1{,}25\,\%$. Si `plt.show()` no abre ventana, mira `diagnostico_pronostico.png`.

## Ejercicios

**Ejercicio 11.1** ★☆☆. Con $n=100$ residuos, las tres primeras autocorrelaciones son $0{,}2$; $-0{,}1$ y $0{,}15$ y el modelo tiene un coeficiente MA estimado. Calcula $Q_{BP}$ y $Q_{LB}$ con $h=3$ y decide al 5 % (crítico de la $\chi^2_2$: $5{,}99$; de la $\chi^2_3$: $7{,}81$). ¿Y si se olvidara restar el coeficiente?

**Pista.** $Q_{BP}=n\sum\hat\rho_k^2$; en $Q_{LB}$ cada término se multiplica por $n(n+2)/(n-k)$. Los grados de libertad son $h-p-q$.

**Solución.** $Q_{BP}=7{,}25$ y $Q_{LB}=100\cdot102\,(0{,}04/99+0{,}01/98+0{,}0225/97)=7{,}53$. Con $3-1=2$ grados de libertad el crítico es $5{,}99$: rechaza ($p=0{,}023$). Con 3 grados de libertad el crítico sería $7{,}81$ y no rechazaría ($p=0{,}057$): olvidar restar los coeficientes vuelve la prueba demasiado permisiva.

**Ejercicio 11.2** ★☆☆. El residuo de abril de 2020 sin intervención vale $-0{,}0816$ y $\hat\sigma=0{,}01399$. ¿Cuántas desviaciones típicas es, y qué probabilidad hay (si fueran normales) de ver uno así entre 215 meses?

**Pista.** $z=0{,}0816/0{,}01399$; la probabilidad bilateral es $2\,P(Z>|z|)$ y para $215$ meses se multiplica (aproximadamente) por $215$.

**Solución.** $z=-5{,}83$ ($-5{,}71$ con la desviación muestral de los residuos). La probabilidad bilateral es $5{,}5\cdot10^{-9}$ por mes y $1{,}2\cdot10^{-6}$ en 215 meses: no es azar, es un suceso con causa conocida.

**Ejercicio 11.3** ★★☆. Se ajusta ruido blanco a un MA(1) con $\theta_1=0{,}5$ (convención $1+\theta_1B$), cuya $\rho(1)=0{,}4$. Con $h=1$ y sin coeficientes estimados, $Q\approx n\hat\rho_1^2$ y el crítico del 5 % es $3{,}84$. ¿Qué $n$ hace falta para detectar el error? ¿Y si $\rho(1)=0{,}2$?

**Pista.** Con $\hat\rho_1\approx\rho(1)$, hay que despejar $n\rho(1)^2>3{,}84$.

**Solución.** $n>3{,}84/0{,}16=24$; con $\rho(1)=0{,}2$, $n>3{,}84/0{,}04=96$. La potencia depende del cuadrado de la autocorrelación que falta: el diagnóstico no demuestra que el modelo es verdadero, solo que no se le ve el defecto.

**Ejercicio 11.4** ★★☆. En el IMA(1,1) $\nabla x_t=(1-\theta B)Z_t$ con $\theta=0{,}541$ un atípico aditivo de tamaño $\omega$ en $\tau$. Calcula los residuos que deja en $\tau,\tau+1,\dots,\tau+4$ y demuestra que, sumando todos, el atípico se compensa ($\sum_{j\ge0}\omega\pi_j=0$).

**Pista.** Aquí $\pi_0=1$ y $\pi_j=-(1-\theta)\theta^{j-1}$ para $j\ge1$.

**Solución.** Los residuos son $\omega\pi_j$: $\omega$; $-0{,}459\omega$; $-0{,}248\omega$; $-0{,}134\omega$; $-0{,}073\omega$. La suma completa es $\omega\pi(1)=0$, porque $\pi(z)(1-\theta z)=1-z$ en $z=1$ da $\pi(1)(1-\theta)=0$ y $\theta\ne1$: el atípico se devuelve entero en los meses siguientes, con signo contrario.

**Ejercicio 11.5** ★★☆. Para el MA(1) $X_t=Z_t+\theta_1Z_{t-1}$ con $\theta_1=0{,}5$ y $\sigma^2=1$ y los datos $1$; $-0{,}5$ y $0{,}8$ del ejemplo del [cap. 10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html), con innovaciones $1$; $-0{,}9$ y $1{,}2286$ y $v_2=1{,}0119$, calcula $c_{3,1}$, el pronóstico $\hat x_4$ y su intervalo del 95 % con $v_3$.

**Pista.** En un MA(1), $c_{n,1}=\gamma(1)/v_{n-1}$ y $c_{n,j}=0$ si $j\ge2$; luego $\hat x_4=c_{3,1}\cdot1{,}2286$ y $v_3=\gamma(0)-c_{3,1}^2v_2$, con $\gamma(0)=1{,}25$ y $\gamma(1)=0{,}5$.

**Solución.** $c_{3,1}=0{,}5/1{,}0119=0{,}4941$ y $\hat x_4=0{,}4941\cdot1{,}2286=0{,}607$. El error es $v_3=1{,}25-0{,}4941^2\cdot1{,}0119=1{,}0029$ y el intervalo, $0{,}607\pm1{,}96\sqrt{1{,}0029}$, es decir $(-1{,}36;\,2{,}57)$.

**Ejercicio 11.6** ★☆☆. Con $\hat\sigma=0{,}01168$ y los pesos $\psi_0=1$, $\psi_1=\dots=\psi_{11}=0{,}459$, calcula el error típico a 12 meses, el ancho del intervalo del 95 % en el logaritmo y cuántas veces es el error de 1 mes.

**Pista.** $v(12)=\sigma^2(1+11\cdot0{,}459^2)$; el ancho en el log es $2\cdot1{,}96\cdot\sqrt{v(12)}$.

**Solución.** $1+11\cdot0{,}2107=3{,}317$, raíz $1{,}821$: el error típico es $0{,}01168\cdot1{,}821=0{,}02127$, $1{,}82$ veces el de un mes. El ancho es $2\cdot1{,}96\cdot0{,}02127=0{,}0834$, cerca del $8{,}3\,\%$ del nivel.

**Ejercicio 11.7** ★★☆. En un AR(1), $v(h)=\sigma^2(1-\phi^{2h})/(1-\phi^2)$. Demuéstralo y calcula, con $\phi=0{,}9$, desde qué $h$ el error típico supera el 95 % de su límite $\sigma/\sqrt{1-\phi^2}$.

**Pista.** Aquí $\psi_j=\phi^j$ y $\sum_{j<h}\phi^{2j}$ es una suma geométrica; el 95 % del error típico pide $\sqrt{1-\phi^{2h}}\ge0{,}95$.

**Solución.** $v(h)=\sigma^2\sum_{j<h}\phi^{2j}$ es una suma geométrica, y tiende a $\sigma^2/(1-\phi^2)=\gamma(0)$. Se pide $\sqrt{1-0{,}81^h}\ge0{,}95$, es decir $0{,}81^h\le0{,}0975$ y $h\ge11{,}05$: el primer entero es $h=12$ ($0{,}81^{11}=0{,}0985$ no alcanza) y desde ahí el error típico casi no cambia. Con $\phi=0{,}99$ haría falta mucho más: el modelo se parece a uno integrado.

**Ejercicio 11.8** ★★★. Con `series.py`: (a) reproduce $Q(12)=15{,}50$ del modelo final con la fórmula [(11.1)](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#eq:st11-lb); (b) calcula $Q(h)$ para $h=6,12,18,24,36$ y comenta; (c) remuestrea los residuos ($B=4\,000$, semilla 2026) y compara el ancho del intervalo de diciembre de 2024 con el gaussiano ($8{,}3\,\%$).

**Pista**

`acorr_ljungbox(res, lags=[...], model_df=2)` da los $Q$; para (c) usa la recursión [(11.3)](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html#eq:st11-rec) con innovaciones futuras sorteadas de los residuos centrados.

**Solución.** (b) $10{,}82$ ($p=0{,}029$, 4 gl); $15{,}50$ ($0{,}115$); $20{,}56$ ($0{,}196$); $32{,}32$ ($0{,}072$); $42{,}04$ ($0{,}162$): una de cinco rechaza, lo esperable por azar. (c) Con residuos casi normales sale cerca de $8{,}6\,\%$, unas décimas más que el gaussiano.

## Con la IA

### Prompt para la IA: Diagnostica este modelo y dime si puedo pronosticar con él

```
Te paso un modelo ARIMA o SARIMA con su estimación ($\hat\sigma$, AIC), $n$, Ljung-Box con $h$ = 10 y 2s, Jarque-Bera, el residuo estandarizado mayor con su fecha y el correlograma de los residuos. Dime, en orden: si los residuos parecen ruido blanco y con cuántos grados de libertad lo comprobaste; si hay atípicos y qué causa conocida justificaría una intervención; si algún coeficiente sobra; y qué intervalo recomiendas (gaussiano o por remuestreo). Si falta un dato para concluir, dime cuál.
```

## La idea clave

Un modelo está listo cuando sus residuos ya no tienen nada que predecir: se comprueba con el correlograma y Ljung-Box, $Q=n(n+2)\sum\hat\rho_k^2/(n-k)\sim\chi^2_{h-p-q}$, con Jarque-Bera, los atípicos y el sobreajuste. Un atípico aditivo se reparte en los residuos con los pesos $\pi$, infla $\hat\sigma$ y se disfraza de estructura; se corrige con una intervención de causa conocida (en la demanda, $Q(12)$ pasa de $20{,}50$ a $15{,}50$). El predictor se calcula recursivamente y el error a $h$ pasos tiene varianza $\sigma^2\sum_{j<h}\psi_j^2$: crece con $h$, se estabiliza en $\gamma(0)$ si el modelo es estacionario y diverge si es integrado. Los intervalos gaussianos suponen innovaciones normales; con residuos asimétricos se remuestrean. Y todo se juzga con datos reservados y origen móvil: en 2024 los 12 meses reales cayeron en el intervalo del 95 %, con MAPE de $1{,}28\,\%$.

*Un modelo está listo cuando sus residuos ya no tienen nada que predecir, y su pronóstico vale tanto como su intervalo.*

## Pruébate

### Pruébate

- **¿Por qué los residuos de un buen modelo deben ser ruido blanco?**
  Respuesta: Porque el error del mejor predictor a un paso es la innovación, sin correlación con el pasado; si hay autocorrelación, el pasado todavía predice.
- **¿Qué distribución tiene el estadístico de Ljung-Box?**
  Respuesta: Aproximadamente $\chi^2$ con $h-p-q$ grados de libertad (coeficientes ARMA estimados, estacionales incluidos; los de intervención no cuentan).
- **¿Qué deja un atípico aditivo en los residuos?**
  Respuesta: El atípico completo en su mes y, después, $\omega\pi_1,\omega\pi_2,\dots$, de signo contrario y decayendo; suman cero.
- **¿Cuándo se estabiliza el error de predicción a $h$ pasos?**
  Respuesta: $v(h)=\sigma^2\sum_{j<h}\psi_j^2$ solo crece; converge a $\gamma(0)$ en un modelo estacionario y diverge en uno integrado.
- **¿Cuándo conviene el remuestreo en vez del intervalo gaussiano?**
  Respuesta: Cuando los residuos no son normales (asimétricos o de colas pesadas).
- **¿Qué ventaja tiene el origen móvil sobre reservar un solo año?**
  Respuesta: Repite la evaluación con varios orígenes, reestimando sin usar el futuro, y da el error por horizonte.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de McLeod y Li y qué detecta en los cuadrados de los residuos que Ljung-Box no ve?
   Pista: busca «McLeod-Li test squared residuals ARCH».
2. ¿Cómo se detectan atípicos sin saber su causa y de qué tipo son (procedimiento de Chen y Liu)?
   Pista: busca «Chen Liu outlier detection ARIMA additive innovational level shift».
3. ¿Qué es el error absoluto medio escalado (MASE) y qué problema del MAPE resuelve?
   Pista: busca «MASE mean absolute scaled error Hyndman Koehler».
4. ¿Qué es la prueba de Diebold y Mariano y para qué sirve al comparar dos pronósticos?
   Pista: busca «Diebold-Mariano test forecast accuracy».
5. ¿Qué corrige el bootstrap de Pascual, Romo y Ruiz respecto de remuestrear solo los residuos?
   Pista: busca «Pascual Romo Ruiz bootstrap prediction intervals ARIMA».

## Para saber más

### Para saber más

- [Prediction interval](https://en.wikipedia.org/wiki/Prediction_interval) · intervalos de predicción frente a intervalos de confianza, en inglés
- [Mean absolute percentage error](https://en.wikipedia.org/wiki/Mean_absolute_percentage_error) · el MAPE y sus límites, en inglés
- [Ljung–Box test](https://en.wikipedia.org/wiki/Ljung%E2%80%93Box_test) · el estadístico y su distribución, en inglés
- [acorr_ljungbox en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.diagnostic.acorr_ljungbox.html) · la función de la práctica, con model_df
- [get_forecast en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.tsa.statespace.sarimax.SARIMAXResults.get_forecast.html) · el pronóstico con intervalos de la práctica
- [Box.test en R](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/box.test.html) · Box-Pierce y Ljung-Box en stats, con fitdf
