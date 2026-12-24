---
titulo: "La representación espectral de un proceso estacionario"
curso: "Series de tiempo"
posicion: "Capítulo 06 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
