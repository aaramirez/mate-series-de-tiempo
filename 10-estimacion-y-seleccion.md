---
titulo: "Estimación de parámetros y selección del modelo"
curso: "Series de tiempo"
posicion: "Capítulo 10 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
