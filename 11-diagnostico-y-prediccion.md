---
titulo: "Diagnóstico y predicción"
curso: "Series de tiempo"
posicion: "Capítulo 11 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
