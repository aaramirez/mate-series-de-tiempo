---
titulo: "La predicción lineal en el espacio de Hilbert L²"
curso: "Series de tiempo"
posicion: "Capítulo 03 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/03-prediccion-lineal-y-hilbert.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
