---
titulo: "Procesos lineales, autorregresivos y de promedios móviles"
curso: "Series de tiempo"
posicion: "Capítulo 04 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
