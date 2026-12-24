---
titulo: "Procesos integrados: ARIMA"
curso: "Series de tiempo"
posicion: "Capítulo 07 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
