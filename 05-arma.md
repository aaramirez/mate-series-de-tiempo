---
titulo: "Procesos ARMA causales e invertibles"
curso: "Series de tiempo"
posicion: "Capítulo 05 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
