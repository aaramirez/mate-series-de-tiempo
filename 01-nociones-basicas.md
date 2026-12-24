---
titulo: "Series de tiempo, estacionariedad y autocorrelación"
curso: "Series de tiempo"
posicion: "Capítulo 01 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
