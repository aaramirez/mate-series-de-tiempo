---
titulo: "Identificación del modelo"
curso: "Series de tiempo"
posicion: "Capítulo 09 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
