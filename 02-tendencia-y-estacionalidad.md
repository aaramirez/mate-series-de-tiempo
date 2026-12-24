---
titulo: "Estimación y supresión de la tendencia y la estacionalidad"
curso: "Series de tiempo"
posicion: "Capítulo 02 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
