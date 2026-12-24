---
titulo: "Procesos estacionales: SARIMA"
curso: "Series de tiempo"
posicion: "Capítulo 08 de 11"
url: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Procesos estacionales: SARIMA

*La demanda de electricidad de agosto se parece a la de agosto del año pasado más que a la de julio: la dependencia no solo viene del mes anterior, también de doce meses atrás. Este capítulo distingue la estación **determinística** (un patrón fijo más ruido) de la **estocástica** (un patrón que se va corriendo) y muestra que la diferencia estacional trata a la primera como una media móvil estacional con $\Theta=1$, no invertible, y a la segunda con $\Theta<1$. Después se demuestra qué huella dejan en la autocorrelación los procesos puramente estacionales (un AR estacional da picos que decaen en 12, 24 y 36 y una parcial que se corta en 12), se construye el modelo multiplicativo SARIMA$(p,d,q)(P,D,Q)_s$ con el producto de polinomios en $B$ y en $B^{s}$, y se calcula por completo la autocorrelación del **modelo de las líneas aéreas**, $\nabla\nabla_{12}\log x_t=(1-\theta B)(1-\Theta B^{12})Z_t$: solo es distinta de cero en los retardos 1, 11, 12 y 13, con $\rho(11)=\rho(13)=\rho(1)\rho(12)$. Con los pasajeros de Box y Jenkins las estimaciones son $\hat\theta=0{,}4017$ y $\hat\Theta=0{,}5567$, y la demanda eléctrica tiene la misma huella en su correlograma.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 2](https://aaramirez.github.io/mate-series-de-tiempo/02-tendencia-y-estacionalidad.html) se vio que la diferencia estacional $\nabla_s=1-B^s$ anula una estación fija, y en el [cap. 7](https://aaramirez.github.io/mate-series-de-tiempo/07-arima.html) que $\nabla=1-B$ y la integración llevan a los modelos **ARIMA** (*autoregressive integrated moving average*, autorregresivo integrado de media móvil). Aquí las dos ideas se juntan: la dependencia que se repite cada $s$ periodos ($s=12$ en una serie mensual) se modela con **los mismos polinomios de los caps. [4](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html) y [5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html), evaluados en $B^s$**, y se multiplican por los de la dependencia de un mes al siguiente. El resultado es el modelo **SARIMA** (*seasonal ARIMA*, ARIMA estacional). Es la pieza que faltaba para que la demanda eléctrica, con su pico de verano, entre al ciclo de Box y Jenkins de los caps. [9](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html), [10](https://aaramirez.github.io/mate-series-de-tiempo/10-estimacion-y-seleccion.html) y [11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html). En este capítulo la demanda es un ejemplo: no se le ajusta todavía el modelo final.

*Diagrama: **Del dato al modelo estacional.** Cinco pasos: mirar el perfil de cada año, transformar, quitar la estación con $\nabla_{12}$, quitar la tendencia con $\nabla$ y leer el correlograma de lo que queda. A la derecha, lo que sale con la demanda: la desviación típica baja de $0{,}2023$ a $0{,}0199$ con la diferencia estacional y a $0{,}0195$ con las dos, y el correlograma final tiene picos en 1, 11, 12 y 13.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-1))

## El concepto de estacionalidad y sus tipos: determinística y estocástica

> **Imagínalo así.** La fiesta del pueblo cae siempre el mismo fin de semana de agosto: así de fija es una estación **determinística**. Pero hay fiestas que se corren: un año se adelantan, otro se atrasan, y el que organiza no sabe cuándo caerá la siguiente. Esa es la estación **estocástica**. Las dos «se repiten cada año»; lo que cambia es cuánto se puede confiar en que el patrón de este año sea el del año pasado.

Una serie tiene **estacionalidad** (*seasonality*) de periodo $s$ cuando su comportamiento se repite, en parte, cada $s$ observaciones: $s=12$ en datos mensuales, $s=4$ en trimestrales, $s=7$ en diarios con ciclo semanal. Hay dos maneras de pensar esa repetición.

**Definición 8.1** (estacionalidad determinística y estocástica). Una serie $\{X_t\}$ tiene **estacionalidad determinística** (*deterministic seasonality*) de periodo $s$ si

$$
X_t=m_t+s_t+Y_t,\qquad s_{t+s}=s_t,\quad s_1+\cdots+s_s=0,\tag{8.1}
$$

con $m_t$ una tendencia, $s_t$ un patrón fijo de periodo $s$ y $\{Y_t\}$ estacionario. Tiene **estacionalidad estocástica** (*stochastic seasonality*) cuando el patrón cambia con el tiempo; el modelo más sencillo es el **paseo al azar estacional** (*seasonal random walk*)

$$
X_t=S_t+Z_t,\qquad S_t=S_{t-s}+\omega_t,\tag{8.2}
$$

con $\omega_t$ y $Z_t$ independientes, ambos **ruido blanco** (RB, *white noise*), $\omega_t\sim\mathrm{RB}(0,\sigma_\omega^2)$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$: cada mes es el del año pasado más una perturbación.

El patrón fijo de [(8.1)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-det) se estima con indicadoras por mes o con ondas seno y coseno (cap. 2). El paseo al azar estacional es el hermano del [paseo al azar](https://aaramirez.github.io/mate-procesos-estocasticos/02-paseo-al-azar.html) del cap. 7, con paso $s$ en lugar de 1: no tiene un patrón propio al que volver. La diferencia estacional trata a los dos de manera distinta, y de ahí sale el parámetro $\Theta$ del resto del capítulo.

**Proposición 8.2** (la diferencia estacional de una estación determinística). Sea $X_t=s_t+Z_t$ con $s_{t+s}=s_t$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Entonces $W_t=\nabla_sX_t=Z_t-Z_{t-s}$ es estacionaria, con

$$
\gamma_W(0)=2\sigma^2,\qquad\gamma_W(\pm s)=-\sigma^2,\qquad\gamma_W(h)=0\ \text{en los demás retardos},
$$

es decir, $\rho_W(s)=-\tfrac12$. Es una media móvil estacional $(1-\Theta B^s)Z_t$ con $\Theta=1$ (aquí $\Theta>0$ con el signo menos de Box y Jenkins; ver la sección 4), y **no es invertible**: $Z_t$ no se puede escribir como una serie convergente de los $W_{t-j}$.

**Demostración · [Proposición 8.2](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-det).** Como $s_t-s_{t-s}=0$, $\nabla_sX_t=Z_t-Z_{t-s}$. La media es 0 y $\gamma_W(h)=\operatorname{Cov}(Z_t-Z_{t-s},Z_{t+h}-Z_{t+h-s})$. En $h=0$ solo sobreviven los dos cuadrados: $2\sigma^2$. En $h=\pm s$ solo se cruza $Z_{t-s}$ con $Z_{t}$ (o al revés), con signo menos: $-\sigma^2$. En cualquier otro $h$ no hay índices en común y la covarianza es 0. Entonces $\rho_W(s)=-\sigma^2/(2\sigma^2)=-\tfrac12$. Si fuera invertible, el inverso formal sería $Z_t=\sum_{j\ge0}W_{t-js}$, pero las sumas parciales valen $\sum_{j=0}^{k-1}W_{t-js}=Z_t-Z_{t-ks}$ (se anulan por pares) y $Z_{t-ks}$ no tiende a 0 en media cuadrática (su varianza es siempre $\sigma^2$): la serie no converge. $\blacksquare$

∎

Esto es una **sobrediferenciación** (cap. 7): se quitó una estación que ya era fija y se pagó con una media móvil estacional con raíz sobre el círculo unidad. La estación estocástica da un resultado distinto.

**Proposición 8.3** (la diferencia estacional de una estación estocástica). En el modelo [(8.2)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-sto), sea $r=\sigma_\omega^2/\sigma^2$. Entonces $W_t=\nabla_sX_t=\omega_t+Z_t-Z_{t-s}$ es estacionaria, con $\gamma_W(0)=\sigma_\omega^2+2\sigma^2$, $\gamma_W(\pm s)=-\sigma^2$ y cero en los demás retardos:

$$
\rho_W(s)=-\frac{1}{2+r}.\tag{8.3}
$$

Tiene las mismas autocovarianzas que una media móvil estacional $(1-\Theta B^s)e_t$ (con el signo de la sección 4) con $e_t\sim\mathrm{RB}(0,\sigma_e^2)$ y $0<\Theta\le1$ fijado por $r=(1-\Theta)^2/\Theta$. Con $r=0$ (sin deriva) es la proposición anterior, $\Theta=1$; cuando $r$ crece, $\Theta$ baja hacia 0.

**Demostración · [Proposición 8.3](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-sto).** Como $\omega_t$ es independiente de $Z$, la varianza suma las tres: $\sigma_\omega^2+\sigma^2+\sigma^2$. El único par de términos que se repite entre $W_t$ y $W_{t+s}$ es $-Z_{t-s+s}=-Z_t$ de $W_{t+s}$ con $+Z_t$ de $W_t$: covarianza $-\sigma^2$; las $\omega$ no se repiten. Un $(1-\Theta B^s)e_t$ tiene $\gamma(0)=\sigma_e^2(1+\Theta^2)$ y $\gamma(s)=-\Theta\sigma_e^2$. Igualando, $\Theta\sigma_e^2=\sigma^2$ y $(1+\Theta^2)\sigma_e^2=\sigma_\omega^2+2\sigma^2$; el cociente da $(1+\Theta^2)/\Theta=r+2$, o sea $r=(1-\Theta)^2/\Theta$. Para cada $r\ge0$ hay una sola solución en $(0,1]$ (la otra es $1/\Theta$); que el proceso $W$ tiene esa representación con ruido blanco $e_t$ se justifica con la generadora de autocovarianzas del [cap. 5](https://aaramirez.github.io/mate-series-de-tiempo/05-arma.html), como en el par de MA(1) con $\theta$ y $1/\theta$. $\blacksquare$

∎

De la ecuación [(8.3)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-rho-s) sale una lectura útil: **$\Theta$ mide qué tan fija es la estación**. Cerca de 1, la estación casi no se mueve y la diferencia estacional la sobrediferencia; cerca de 0, la estación se mueve tanto que diferenciar es lo correcto. Con los pasajeros de Box y Jenkins, $\hat\Theta=0{,}5567$ equivale, si la estación fuera un paseo al azar estacional más ruido, a $r=0{,}353$: una deriva con $35\,\%$ de la varianza del ruido.

*Diagrama: **Dos maneras de repetirse cada año.** Diez años de un perfil mensual simulado (semilla 2026), cada año una curva, los más recientes más oscuros. A la izquierda, un patrón fijo más ruido: las curvas forman una banda. A la derecha, un paseo al azar estacional: las curvas se separan y el patrón cambia de forma. Debajo, qué le hace $\nabla_{12}$ a cada una.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-2))

*Diagrama: **El parámetro $\Theta$ como medida de cuánto se mueve la estación.** Con una estación que es un paseo al azar estacional más ruido y $r$ la varianza de la deriva relativa a la del ruido, $\Theta=1$ si $r=0$ ($\rho_W(12)=-0{,}5$), $\Theta=0{,}382$ si $r=1$ ($\rho_W(12)=-\tfrac13$) y $\Theta\to0$ si $r\to\infty$. El valor de los pasajeros, $0{,}5567$, queda en $r=0{,}353$.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-10))

**Con la demanda.** Para ver el patrón de cada año sin la tendencia se resta del logaritmo su media móvil $2\times12$ (cap. 2): lo que queda es el efecto de cada mes sobre el nivel de su año. En los 18 años de 2006 a 2023 las curvas casi coinciden. Agosto sube en promedio $9{,}6\,\%$ sobre el nivel del año, con una desviación entre años de $1{,}0$ puntos; enero baja $4{,}2\,\%$, también con $1{,}0$ puntos. En proporción la estación es casi fija. En gigavatios hora, no: agosto supera a la media de su año en $346$ GWh en 2005, en $465$ en 2014 y en $656$ en 2024, porque el nivel sube y la estación es **multiplicativa**. Por eso el curso trabaja con $\log y_t$ (cap. 9): en logaritmos la amplitud estacional deja de crecer y $\Theta$ cerca de 1 es posible.

*Diagrama: **La estación de la demanda es fija en proporción y crece en cantidad.** A la izquierda, el efecto de cada mes sobre el nivel del año, de 2006 a 2023: las 18 curvas casi coinciden. A la derecha, agosto menos la media del año en GWh: $346$, $465$ y $656$ en 2005, 2014 y 2024.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-3))

> **Laboratorio interactivo: Estacionalidad determinística frente a estocástica: sube la deriva de la estación y mira cómo cambia el patrón de un año a otro**
>
> A la izquierda, diez años de una estación fija más ruido. A la derecha, la misma serie con una deriva de la estación, de varianza $r$ veces la del ruido, o la demanda real. Debajo, la autocorrelación de la diferencia estacional, con su valor teórico $-1/(2+r)$ en el retardo 12. ¿Con qué $r$ se ve que el patrón se corre? ¿Qué $\Theta$ implica la autocorrelación muestral y qué tan lejos queda del valor de los pasajeros? ¿La demanda real se parece más a la izquierda o a la derecha?
>
> Las dos series comparten el mismo ruido y el mismo patrón inicial; solo cambia la deriva de la estación en el panel de la derecha. Sube r y mira cómo los años se separan y cómo el valor del retardo 12 de la diferencia estacional se acerca a cero (Θ baja de 1 hacia 0). Con la demanda real compara cuánto se separan los años.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-2

Una estación estocástica no se pronostica como una fija: el error incluye la deriva acumulada, que crece con los años hacia adelante (cap. [11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html)). Qué tan fija es la de una serie concreta se decide con los perfiles por año y con el $\Theta$ estimado (cap. 10).

## Autocorrelación y autocorrelación parcial de procesos estacionales

> **Imagínalo así.** Un eco en un valle tarda un tiempo fijo en volver. Si gritas una vez, oyes un eco a los 12 segundos, otro más débil a los 24 y uno más débil a los 36; entre un eco y otro, silencio. Un **AR** (*autoregressive*, autorregresivo) estacional es un eco de periodo 12, y un **MA** (*moving average*, media móvil) estacional es un eco que se oye una sola vez.

Se llama **proceso estacional puro** de periodo $s$ al que solo usa los retardos múltiplos de $s$. Es el AR y el MA de los caps. 4 y 5 con $B$ reemplazado por $B^s$. Los resultados son los mismos con el reloj de $s$ en $s$.

**Proposición 8.4** (la autocorrelación del AR estacional). Sea $X_t=\Phi X_{t-s}+Z_t$ con $|\Phi|<1$ y $Z_t\sim\mathrm{RB}(0,\sigma^2)$. La única solución estacionaria es $X_t=\sum_{j\ge0}\Phi^jZ_{t-js}$ y tiene

$$
\rho(ks)=\Phi^{k}\ (k\ge0),\qquad\rho(h)=0\ \text{si $h$ no es múltiplo de $s$}.\tag{8.4}
$$

Su autocorrelación parcial es $\phi_{ss}=\Phi$ y $\phi_{hh}=0$ para todo $h\ne s$ (con $h\ge1$).

**Demostración · [Proposición 8.4](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-sar).** La serie $\sum_j\Phi^jZ_{t-js}$ converge en media cuadrática porque $\sum_j\Phi^{2j}<\infty$ (cap. 3) y satisface la ecuación: $\Phi X_{t-s}+Z_t=\sum_{j\ge1}\Phi^{j}Z_{t-js}+Z_t=X_t$. Es el proceso lineal de pesos $\psi_{js}=\Phi^j$ y $\psi_i=0$ si $s\nmid i$. Por la fórmula $\gamma(h)=\sigma^2\sum_i\psi_i\psi_{i+h}$ (cap. 4), si $h$ no es múltiplo de $s$ no hay dos pesos no nulos a distancia $h$ y $\gamma(h)=0$; si $h=ks$, $\gamma(ks)=\sigma^2\sum_j\Phi^j\Phi^{j+k}=\sigma^2\Phi^k/(1-\Phi^2)$, y al dividir por $\gamma(0)=\sigma^2/(1-\Phi^2)$ queda $\Phi^k$. Para la parcial, si $h<s$ todas las autocorrelaciones $\rho(1),\dots,\rho(h)$ valen 0, luego $\Gamma_h=I$ y el vector del lado derecho de las ecuaciones de predicción es $0$: $\phi_{hh}=0$. En $h=s$ el vector es $(0,\dots,0,\Phi)$ con $\Gamma_s=I$, así que $\phi_{ss}=\Phi$. Para $h>s$, el proceso es un AR($s$) (con $\phi_s=\Phi$ y los demás coeficientes nulos) y la parcial de un AR($p$) se anula después de $p$ (cap. 3). $\blacksquare$

∎

Para el **MA estacional** $X_t=Z_t-\Theta Z_{t-s}$ pasa lo simétrico: $\rho(s)=-\Theta/(1+\Theta^2)$ y cero en los demás retardos, y la parcial decae **en los múltiplos de $s$**. Con $\Theta=0{,}7$ y $s=12$, la parcial vale $-0{,}470$, $-0{,}283$ y $-0{,}186$ en los retardos 12, 24 y 36 y exactamente cero en los demás: un MA estacional es doce MA(1) intercalados, uno por cada mes del año, sin relación entre sí. El cuadro resume lo que se busca en un correlograma.

*Diagrama: **Patrones teóricos de los procesos estacionales puros ($s=12$).** AR estacional con $\Phi=0{,}7$: la autocorrelación decae como $\Phi^k$ en 12, 24 y 36 y la parcial se corta en 12. MA estacional con $\Theta=0{,}7$: la autocorrelación se corta en 12 y la parcial decae en múltiplos de 12. Es el cuadro de los AR y MA del cap. 4 con los retardos multiplicados por 12.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-6))

> **Laboratorio interactivo: Un AR estacional puro: mueve $\Phi$ y mira la autocorrelación con picos en 12, 24 y 36 que decaen, y la parcial que se corta en 12**
>
> Simulas $x_t=\Phi x_{t-12}+Z_t$ con semilla 2026. Primero apuestas dónde se corta la autocorrelación parcial (tras el retardo 12, 24 o 36); después la revelas y comparas la teórica ($\Phi$ en 12 y cero en los demás) con la muestral. ¿Qué pasa con el signo de los picos si $\Phi<0$? ¿Cuánto tarda en decaer con $\Phi=0{,}95$? ¿Con cuántos datos se distinguen bien los picos de la banda?
>
> El proceso es x_t = Φ x_t−12 + Z_t. Antes de revelar la autocorrelación parcial, apuesta con el deslizador dónde se corta: después del retardo 12, 24 o 36. La autocorrelación se ve desde el inicio.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-4

En un modelo **mixto**, con parte regular y parte estacional, el patrón se combina: la autocorrelación en los retardos cercanos a un múltiplo de 12 repite la forma de la parte regular. Con la demanda en niveles, $r_1=0{,}972$, $r_6=0{,}794$ y $r_{12}=0{,}867$: una autocorrelación que decae muy lento y ondula, que no se puede leer así porque la tendencia la domina. Antes de buscar el patrón hay que diferenciar, que es el tema de la siguiente sección.

## La diferenciación estacional

> **Imagínalo así.** Para saber si un mes fue bueno hay dos comparaciones: contra el mes anterior (que mezcla estación y tendencia) o contra **el mismo mes del año pasado** (que ya no tiene estación). La diferencia estacional hace la segunda: resta a cada dato el de hace un año.

La **diferencia estacional** (*seasonal difference*) de periodo $s$ es $\nabla_sX_t=X_t-X_{t-s}=(1-B^s)X_t$. Sobre el logaritmo de una serie mensual, $\nabla_{12}\log y_t$ es la tasa de crecimiento anual continua: un cambio de $0{,}0316$ es un crecimiento de $3{,}2\,\%$ respecto al mismo mes del año anterior (con la demanda, la media de $\nabla_{12}\log y_t$ es $0{,}0316$). Se factoriza como

$$
1-B^s=(1-B)(1+B+\cdots+B^{s-1}),\tag{8.5}
$$

una diferencia regular por una suma de $s$ términos consecutivos: la suma de un año completo, que es la que elimina la estación.

**Proposición 8.5** (qué anulan las diferencias). Si $x_t=a+bt+s_t$ con $s_{t+s}=s_t$, entonces $\nabla_sx_t=bs$ (constante) y $\nabla\nabla_sx_t=0$. Más en general, $\nabla_s$ anula todo patrón de periodo $s$ y $\nabla\nabla_s$ anula, además, toda tendencia lineal.

**Demostración · [Proposición 8.5](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-dif).** $\nabla_sx_t=b\,t+s_t-b(t-s)-s_{t-s}=bs+(s_t-s_{t-s})=bs$, porque $s_t=s_{t-s}$. Una constante tiene diferencia regular 0: $\nabla(bs)=0$. $\blacksquare$

∎

[Proposición 8.5](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-dif) es la versión determinística de lo que se usa en la práctica: después de $\nabla_s$, una tendencia lineal queda como constante; si quedó una tendencia que se mueve (como en la demanda), se aplica además $\nabla$. Con los **pasajeros**, la desviación típica del logaritmo es $0{,}4415$, la de $\nabla_{12}$ vale $0{,}0616$ y la de $\nabla\nabla_{12}$ baja a $0{,}0458$, así que la segunda diferencia ayuda mucho. Con la **demanda**: $0{,}2023$, $0{,}0199$ y $0{,}0195$, una mejora mínima. La decisión se hace con las pruebas del cap. 9; aquí interesa qué patrón deja cada una: la autocorrelación de $\nabla_{12}\log y_t$ de la demanda tiene $r_1=0{,}519$, $r_2=0{,}345$ y $r_3=0{,}277$, un decaimiento lento que pide $\nabla$, y la de $\nabla\nabla_{12}\log y_t$ tiene los picos de las líneas aéreas, $r_1=-0{,}317$ y $r_{12}=-0{,}451$.

*Diagrama: **Quitar la estación y la tendencia de la demanda.** Tres paneles: $\log y_t$ con tendencia y estación (desviación típica $0{,}2023$), $\nabla_{12}\log y_t$ (la tasa de crecimiento anual, $0{,}0199$) y $\nabla\nabla_{12}\log y_t$ (oscila alrededor de cero, $0{,}0195$). El choque de 2020 aparece como una caída y, un año después, como un rebote: la diferencia estacional compara con el mismo mes del año anterior.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-4))

**Las raíces de $1-B^s$.** Un polinomio de grado $s$ tiene $s$ raíces. En $1-z^s=0$ son las raíces $s$-ésimas de la unidad, y todas están sobre el círculo unidad.

**Proposición 8.6** (las raíces de la diferencia estacional). Las raíces de $1-z^s$ son $z_k=e^{2\pi ik/s}$, $k=0,1,\dots,s-1$: son $s$, distintas y de módulo 1. La raíz $z_0=1$ es la de la diferencia regular; las otras $s-1$ son **raíces unitarias estacionales**, y la de índice $k$ corresponde a un ciclo de $k$ repeticiones por año, de periodo $s/k$ periodos.

**Demostración · [Proposición 8.6](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-raices).** $z^s=1$ implica $|z|=1$, así que $z=e^{i\alpha}$ con $z^s=e^{is\alpha}=1$, es decir $s\alpha=2\pi k$ con $k$ entero: $\alpha=2\pi k/s$, y hay $s$ valores distintos de $\alpha$ en $[0,2\pi)$. Son todas, porque el polinomio tiene grado $s$. La onda $\cos(2\pi kt/s)$ completa $k$ ciclos cada $s$ periodos, o sea su periodo es $s/k$. $\blacksquare$

∎

Con $s=12$ las raíces estacionales dan ciclos de $12$, $6$, $4$, $3$, $2{,}4$ y $2$ meses (las raíces conjugadas comparten ciclo): son las **frecuencias estacionales** del [periodograma](https://aaramirez.github.io/mate-series-de-tiempo/06-representacion-espectral.html) de la demanda, cuyos picos están en $0{,}0837$ y $0{,}167$ ciclos por mes. La diferencia $\nabla_{12}$ las quita todas a la vez, lo que es una forma fuerte de decir que **toda la estación es raíz unitaria**; si solo algunas lo fueran, existen pruebas por frecuencia (las **HEGY**, por las iniciales de Hylleberg, Engle, Granger y Yoo, que no se desarrollan aquí).

*Diagrama: **Las doce raíces de $1-z^{12}$ y las de $1-\Theta z^{12}$.** A la izquierda, las raíces de la diferencia estacional, todas sobre el círculo unidad: la regular $z=1$ y once estacionales con periodos de 12, 6, 4, 3, $2{,}4$ y 2 meses. A la derecha, las de $1-\Theta z^{12}$ para $\Theta=1$, $0{,}95$ y $0{,}5567$: están a distancia $\Theta^{-1/12}$ del origen, que es $1$, $1{,}0043$ y $1{,}0500$. Con $\Theta<1$ quedan fuera del círculo y la media móvil estacional es invertible.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-5))

## El modelo multiplicativo SARIMA(p, d, q)(P, D, Q)ₛ

> **Imagínalo así.** Un año tiene meses y los meses tienen años. Un modelo aditivo pone dos relojes sobre el mismo cuadrante; un modelo **multiplicativo** pone un reloj dentro del otro: un mes se parece a su vecino y, además, a sí mismo hace un año, y a la vez al vecino de hace un año. Ese último vínculo, el tercero, no cuesta ningún parámetro nuevo.

Un modelo **ARMA** (*autoregressive moving average*, autorregresivo de media móvil) con polinomios regulares en $B$ y otro con polinomios estacionales en $B^s$ se **multiplican**.

**Definición 8.7** (el modelo SARIMA). Sea $s$ el periodo, $\phi(z)=1-\phi_1z-\cdots-\phi_pz^p$ y $\theta(z)=1+\theta_1z+\cdots+\theta_qz^q$ los polinomios regulares, y

$$
\Phi(z)=1-\Phi_1z-\cdots-\Phi_Pz^P,\qquad\Theta(z)=1+\Theta_1z+\cdots+\Theta_Qz^Q
$$

los estacionales. El proceso $\{X_t\}$ es un **SARIMA**$(p,d,q)(P,D,Q)_s$ (*seasonal ARIMA*) si $W_t=\nabla^d\nabla_s^DX_t$ satisface

$$
\phi(B)\,\Phi(B^s)\,W_t=\theta(B)\,\Theta(B^s)\,Z_t,\qquad Z_t\sim\mathrm{RB}(0,\sigma^2).\tag{8.6}
$$

Los dos factores de cada lado se multiplican **como polinomios**: $\phi(B)\Phi(B^s)$ es un polinomio de grado $p+sP$ en $B$, y no hay un parámetro por cada retardo, solo $p+P+q+Q$. En la forma sin diferencias, $W_t$ es un ARMA de ese polinomio.

**El signo de $\theta$ y $\Theta$ en el resto del curso.** En la definición general los coeficientes de la media móvil entran con signo más. En los modelos de los caps. 8 a 11 se usa la costumbre de Box y Jenkins para el modelo de las líneas aéreas: $(1-\theta B)(1-\Theta B^{12})$ con $\theta,\Theta>0$, es decir, $\theta_1=-\theta$ y $\Theta_1=-\Theta$. Las bibliotecas usan la forma general: `statsmodels` reporta `ma.L1`$=-0{,}4017$ y `ma.S.L12`$=-0{,}5567$ para lo que aquí es $\theta=0{,}4017$ y $\Theta=0{,}5567$, y R (`arima`) reporta `ma1` y `sma1` también con el signo menos. Es el mismo modelo.

**Proposición 8.8** (causalidad e invertibilidad del ARMA estacional). El **SARMA** (*seasonal ARMA*) estacionario $\phi(B)\Phi(B^s)W_t=\theta(B)\Theta(B^s)Z_t$ es, si $\tilde\phi=\phi(z)\Phi(z^s)$ y $\tilde\theta=\theta(z)\Theta(z^s)$ no tienen raíces comunes, **causal** (*causal*) si y solo si $\phi(z)\ne0$ y $\Phi(z)\ne0$ para $|z|\le1$, y es **invertible** (*invertible*) si y solo si $\theta(z)\ne0$ y $\Theta(z)\ne0$ para $|z|\le1$.

**Demostración · [Proposición 8.8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-causal).** El polinomio autorregresivo del proceso es $\tilde\phi(z)=\phi(z)\Phi(z^s)$ y el de media móvil, $\tilde\theta(z)=\theta(z)\Theta(z^s)$. Por el criterio del cap. 5, el proceso es causal si y solo si $\tilde\phi(z)\ne0$ en $|z|\le1$ (si no hay raíces en común con $\tilde\theta$, que se supone). Un producto se anula si y solo si se anula algún factor, así que basta ver cuándo se anula $\Phi(z^s)$: $\Phi(z^s)=0$ si y solo si $w=z^s$ es raíz de $\Phi$, y entonces $|z|=|w|^{1/s}$. Como $s\ge1$, $|z|\le1$ si y solo si $|w|\le1$. Luego $\tilde\phi$ no tiene raíces en el disco cerrado si y solo si $\phi$ y $\Phi$ no las tienen. La invertibilidad es lo mismo con $\theta$ y $\Theta$. $\blacksquare$

∎

Por ejemplo, $1-\Theta z^{12}$ tiene doce raíces, todas a distancia $|\Theta|^{-1/12}$ del origen: queda invertible si $|\Theta|<1$, y con $\Theta=0{,}5567$ están a $1{,}05$, apenas fuera del círculo (figura anterior). Un $\Theta$ cercano a 1 casi no se distingue, numéricamente, de un $\Theta$ en el círculo.

**Multiplicar da más que sumar.** Compara dos modelos con los mismos dos parámetros, un regular $\theta$ y un estacional $\Theta$: el **multiplicativo** $(1-\theta B)(1-\Theta B^{12})=1-\theta B-\Theta B^{12}+\theta\Theta B^{13}$ y el **aditivo** $1-\theta B-\Theta B^{12}$. El primero tiene un término más, $\theta\Theta B^{13}$, que sale solo de multiplicar: la dependencia de «el mes anterior del año pasado», sin gastar un parámetro. En una serie mensual real esa dependencia suele existir, y por eso el multiplicativo es el modelo habitual.

*Diagrama: **El producto $(1-\theta B)(1-\Theta B^{12})$ en un cuadro de áreas.** Cada celda es el producto de un término de cada factor; la celda de abajo a la derecha, $\theta\Theta B^{13}$, es el término cruzado. A la derecha, los coeficientes con $\theta=0{,}4017$ y $\Theta=0{,}5567$ (el término del retardo 13 vale $0{,}2236$) y, debajo, el modelo aditivo, que no tiene nada en el 13.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-7))

> **Laboratorio interactivo: El SARIMA multiplicativo desarmado: expande $(1-\theta B)(1-\Theta B^{12})$ y mira los coeficientes que aparecen en los retardos 1, 12 y 13**
>
> Mueves $\theta$ y $\Theta$ y eliges entre cuatro modelos: media móvil o autorregresivo, multiplicativo o aditivo. Primero apuestas el coeficiente del retardo 13 del polinomio ya multiplicado y después lo revelas. Abajo ves la autocorrelación teórica que resulta. ¿Qué coeficiente aparece en el 13 en cada caso? ¿Qué retardos de la autocorrelación se llenan solo en el multiplicativo?
>
> Mueve las dos partes y apuesta qué coeficiente aparece en el retardo 13 del polinomio ya multiplicado; después pulsa «Revelar». En el aditivo no hay término cruzado: el retardo 13 vale 0. Abajo, qué hace cada versión con la autocorrelación en 11, 12 y 13.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-3

Un SARIMA se escribe, entonces, con dos triples. $(0,1,1)(0,1,1)_{12}$ quiere decir: una diferencia regular, una estacional, una media móvil regular y una estacional, con $s=12$. En software: `SARIMAX(x, order=(p,d,q), seasonal_order=(P,D,Q,s))` en `statsmodels.tsa.statespace.sarimax` (`SARIMAX` es el SARIMA con regresores exógenos, *seasonal ARIMA with exogenous regressors*; sin regresores es un SARIMA), `arima(x, order=c(p,d,q), seasonal=list(order=c(P,D,Q), period=s))` en R, y `auto.arima` (paquete `forecast`) o `auto_arima` (`pmdarima`) para buscar los órdenes. Los programas oficiales de desestacionalización, X-13ARIMA-SEATS del Census Bureau de Estados Unidos y **TRAMO-SEATS** (*Time series Regression with ARIMA noise, Missing values and Outliers* y *Signal Extraction in ARIMA Time Series*: regresión con ruido ARIMA, datos faltantes y atípicos, y extracción de señal en series ARIMA), usan un SARIMA de este tipo para extender la serie y limpiarla antes de descomponerla.

## El modelo de las líneas aéreas

> **Imagínalo así.** Entre todos los modelos estacionales, uno resuelve la mayoría de los casos con dos números: uno dice qué tanto pesa el pasado inmediato en el presente y otro qué tanto pesa el mismo mes del año pasado. El mejor ejemplo, el que le dio nombre al modelo, es el número de pasajeros de una aerolínea mes a mes.

**Box y Jenkins** (1970) ajustaron a los totales mensuales de pasajeros aéreos internacionales de 1949 a 1960 un SARIMA$(0,1,1)(0,1,1)_{12}$ sobre el **logaritmo** de la serie, y desde entonces se llama **modelo de las líneas aéreas** (*airline model*):

$$
\nabla\nabla_{12}\log x_t=(1-\theta B)(1-\Theta B^{12})Z_t,\qquad0<\theta,\Theta<1.\tag{8.7}
$$

El logaritmo es necesario porque la amplitud de la estación crece con el nivel: en los pasajeros, la diferencia entre el mes más alto y el más bajo del año es de $44$ mil en 1949 y de $232$ mil en 1960. Dos números describen todo: $\theta$ es la memoria de mes a mes, y $\Theta$ qué tan fija es la estación (sección 1). Se usa mucho porque es el modelo mínimo: una diferencia de cada tipo, una media móvil de cada tipo.

Para saber qué correlograma deja se llama $w_t=\nabla\nabla_{12}\log x_t$. Es una media móvil con **cuatro** pesos distintos de cero.

**Teorema 8.9** (la autocorrelación del modelo de las líneas aéreas). Sea $w_t=Z_t-\theta Z_{t-1}-\Theta Z_{t-12}+\theta\Theta Z_{t-13}$ con $Z_t\sim\mathrm{RB}(0,\sigma^2)$. Sus autocovarianzas son

$$
\begin{aligned}
\gamma(0)&=\sigma^2(1+\theta^2)(1+\Theta^2),\\
\gamma(1)&=-\theta\sigma^2(1+\Theta^2),\qquad\gamma(12)=-\Theta\sigma^2(1+\theta^2),\\
\gamma(11)&=\gamma(13)=\theta\Theta\sigma^2,
\end{aligned}\tag{8.8}
$$

y $\gamma(h)=0$ en los demás retardos $h\ge1$. Por tanto

$$
\rho(1)=\frac{-\theta}{1+\theta^2},\qquad\rho(12)=\frac{-\Theta}{1+\Theta^2},\qquad\rho(11)=\rho(13)=\rho(1)\,\rho(12).\tag{8.9}
$$

**Demostración · [Teorema 8.9](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-teo-aire).** Los pesos del proceso lineal son $\psi_0=1$, $\psi_1=-\theta$, $\psi_{12}=-\Theta$, $\psi_{13}=\theta\Theta$ y cero en las demás posiciones. Por la fórmula $\gamma(h)=\sigma^2\sum_j\psi_j\psi_{j+h}$ (cap. 4), solo cuentan los pares de posiciones no nulas a distancia $h$. Las distancias posibles entre las posiciones $\{0,1,12,13\}$ son: $1$ (pares $(0,1)$ y $(12,13)$), $11$ (par $(1,12)$), $12$ (pares $(0,12)$ y $(1,13)$), $13$ (par $(0,13)$) y $0$ (cada posición con ella misma). Entonces: - $h=0$: $\psi_0^2+\psi_1^2+\psi_{12}^2+\psi_{13}^2=1+\theta^2+\Theta^2+\theta^2\Theta^2=(1+\theta^2)(1+\Theta^2)$. - $h=1$: $\psi_0\psi_1+\psi_{12}\psi_{13}=-\theta-\theta\Theta^2=-\theta(1+\Theta^2)$. - $h=11$: $\psi_1\psi_{12}=\theta\Theta$. - $h=12$: $\psi_0\psi_{12}+\psi_1\psi_{13}=-\Theta-\theta^2\Theta=-\Theta(1+\theta^2)$. - $h=13$: $\psi_0\psi_{13}=\theta\Theta$.

Al dividir por $\gamma(0)$ se obtienen $\rho(1)=-\theta/(1+\theta^2)$ y $\rho(12)=-\Theta/(1+\Theta^2)$, y $\rho(11)=\rho(13)=\theta\Theta/[(1+\theta^2)(1+\Theta^2)]$, que es el producto de los dos: $\rho(1)\rho(12)=\frac{-\theta}{1+\theta^2}\cdot\frac{-\Theta}{1+\Theta^2}$. $\blacksquare$

∎

*Diagrama: **El cálculo de la autocovarianza, retardo por retardo.** Los cuatro pesos en las posiciones 0, 1, 12 y 13 y, para cada retardo $h$, los pares de posiciones a esa distancia, su suma de productos y la autocorrelación. En cualquier otro retardo no hay pares y la autocorrelación es cero.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-8))

Con los pasajeros ($\theta=0{,}4017$, $\Theta=0{,}5567$) salen $\rho(1)=-0{,}346$, $\rho(11)=\rho(13)=0{,}147$ y $\rho(12)=-0{,}425$, y $\gamma(0)=1{,}5213\,\sigma^2$. La autocorrelación **muestral** de $w_t$ con los 131 valores es $r_1=-0{,}341$, $r_{11}=0{,}064$, $r_{12}=-0{,}387$ y $r_{13}=0{,}152$. El valor de $r_{11}$ queda lejos del teórico, pero dentro de la banda $\pm1{,}96/\sqrt{131}=\pm0{,}171$ (cap. 1). De los otros 22 retardos hasta el 26, tres asoman apenas fuera de la banda (los retardos 3, 9 y 23, con $-0{,}202$, $0{,}176$ y $0{,}223$): con una banda del 95 % se espera cerca de uno por azar, y ninguno forma una estructura estacional.

*Diagrama: **Teórica contra muestral con los pasajeros.** Las barras verdes son $\rho(h)$ del modelo de las líneas aéreas con $\theta=0{,}4017$ y $\Theta=0{,}5567$ (solo en 1, 11, 12 y 13); los puntos son la autocorrelación muestral de $\nabla\nabla_{12}\log x_t$ con $n=131$. De los otros 22 retardos, tres (3, 9 y 23) asoman apenas fuera de la banda, cerca de lo esperado por azar y sin estructura.* ([ver el diagrama](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-diagrama-9))

> **Laboratorio interactivo: El modelo de las líneas aéreas: mueve $\Theta$ y $\theta$ y mira la autocorrelación con picos en 1, 11, 12 y 13**
>
> Mueves $\theta$ y $\Theta$ y ves a la vez una serie simulada con ese modelo (semilla 2026), la autocorrelación teórica en barras verdes con la muestral en puntos y la banda. Con la lista de arriba comparas con los pasajeros y con la demanda reales. ¿Qué pasa con los picos en 11 y 13 si $\Theta=0$? ¿Y si $\Theta$ se acerca a 1? ¿Se parece la demanda a los pasajeros?
>
> El modelo es ∇∇₁₂ log x_t = (1 − θB)(1 − ΘB¹²) Z_t. Arriba, la serie; abajo, la autocorrelación de su diferencia doble. Con la simulación, la teórica solo es distinta de cero en 1, 11, 12 y 13. Cambia a los pasajeros o a la demanda reales para ver qué tanto se parece a ellos.
>
> Se usa en la página: https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#08-lab-1

**Lo que dice cada parámetro.** El modelo $\nabla\log x_t=(1-\theta B)Z_t$ (sin la parte estacional) es el IMA(1,1) del cap. 7: sus predicciones son un suavizamiento exponencial con $\alpha=1-\theta$, y $\theta$ grande, cercano a 1, es un nivel muy estable. $\Theta$ juega el mismo papel en la estación: una media ponderada de los años anteriores para el perfil de cada mes. Si se deja de lado la parte regular, con $\Theta=0{,}5567$ el perfil de cada mes se actualiza con un peso de $0{,}44$ al último año y el resto con un decaimiento geométrico hacia atrás (los pesos de la forma invertida son $(1-\Theta)\Theta^{k}$).

**La huella en la demanda.** El correlograma de $\nabla\nabla_{12}\log y_t$ de la demanda tiene $r_1=-0{,}317$, $r_{11}=0{,}161$, $r_{12}=-0{,}451$ y $r_{13}=0{,}163$, con banda $\pm0{,}130$. Si el modelo de las líneas aéreas fuera exacto, $r_{11}$ y $r_{13}$ serían aproximadamente $r_1\,r_{12}=0{,}143$: valen $0{,}161$ y $0{,}163$. Es el mismo dibujo de los pasajeros, y el cap. 9 propondrá este modelo para la demanda, el cap. 10 lo estimará y el 11 lo diagnosticará y pronosticará.

### Práctica (en la terminal): Ajusta un SARIMA(0,1,1)(0,1,1)₁₂ a la serie clásica de pasajeros con `statsmodels.tsa.statespace.SARIMAX` y con `arima` en R, y compara

Vas a estimar $\theta$ y $\Theta$ de los pasajeros en Python y en R, a comparar la autocorrelación teórica del modelo con la muestral de la diferencia doble y a mirar los residuos con y sin la media móvil estacional. La carpeta `series` la crea el [cap. 1](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html); si llegaste directo, créala así y baja los datos:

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

1. En Python. Guarda este programa como `sarima_pasajeros.py` en la carpeta.

```
"""SARIMA(0,1,1)(0,1,1)12 sobre los pasajeros aéreos: estimación, autocorrelación teórica contra muestral y residuos.
Uso: python sarima_pasajeros.py   (en la carpeta series, con el entorno activado; escribe sarima_pasajeros.png)"""
import matplotlib.pyplot as plt
import numpy as np
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.statespace.sarimax import SARIMAX
from statsmodels.tsa.stattools import acf

from series import pasajeros

lp = np.log(pasajeros())                      # el logaritmo estabiliza la amplitud de la estación
w = lp.diff().diff(12).dropna()               # w = ∇∇12 log x, 131 valores
print("n de w:", len(w), " r1, r11, r12, r13 muestrales:", np.round(acf(w, nlags=13)[[1, 11, 12, 13]], 3))

modelo = SARIMAX(lp, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)).fit(disp=False)
th, Th = float(-modelo.params["ma.L1"]), float(-modelo.params["ma.S.L12"])   # statsmodels escribe 1 + θ_1 B; el curso, 1 − θ B
print(f"\nθ = {th:.4f}  Θ = {Th:.4f}  σ² = {modelo.params['sigma2']:.6f}  AIC = {modelo.aic:.2f}")

# autocorrelación teórica de (1 − θB)(1 − ΘB¹²)Z: solo 1, 11, 12 y 13
rho = {1: -th / (1 + th**2), 12: -Th / (1 + Th**2)}
rho[11] = rho[13] = rho[1] * rho[12]
print("teórica   r1, r11, r12, r13:", [round(rho[h], 3) for h in (1, 11, 12, 13)])

res = modelo.resid.iloc[13:]                  # se descartan los 13 primeros, que dependen de los valores iniciales
lb = acorr_ljungbox(res, lags=[12], model_df=2)   # Ljung-Box: contrasta si los residuos son ruido blanco
print(f"\nresiduos: r12 = {acf(res, nlags=12)[12]:.3f}  Ljung-Box Q(12) = {lb.lb_stat.iloc[0]:.2f}  p = {lb.lb_pvalue.iloc[0]:.3f}")

# el mismo modelo sin la parte estacional de la media móvil: (0,1,1)(0,1,0)12
sin = SARIMAX(lp, order=(0, 1, 1), seasonal_order=(0, 1, 0, 12)).fit(disp=False)
res2 = sin.resid.iloc[13:]
print(f"sin MA estacional: r12 de los residuos = {acf(res2, nlags=12)[12]:.3f}  AIC = {sin.aic:.2f}")

banda = 1.96 / np.sqrt(len(w))
fig, ejes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)
H = 26
r_w = acf(w, nlags=H)
ejes[0].bar([1, 11, 12, 13], [rho[h] for h in (1, 11, 12, 13)], width=0.5, color="tab:green", label="teórica del modelo")
ejes[0].plot(range(1, H + 1), r_w[1:], "o", color="tab:purple", label="muestral de w")
ejes[0].set_title("∇∇12 log pasajeros")
ejes[0].legend()
for ax, r, titulo in [(ejes[1], acf(res, nlags=H), "residuos del modelo completo"), (ejes[2], acf(res2, nlags=H), "residuos sin MA estacional")]:
    ax.plot(range(1, H + 1), r[1:], "o", color="tab:purple")
    ax.set_title(titulo)
for ax in ejes:
    ax.axhline(0, color="gray", lw=0.8)
    ax.axhline(banda, color="gray", ls="--")
    ax.axhline(-banda, color="gray", ls="--")
    ax.set_xlabel("retardo")
plt.tight_layout()
plt.savefig("sarima_pasajeros.png", dpi=120)
plt.show()
```

```
python sarima_pasajeros.py
```

2. En R. Guarda este guion como `sarima_pasajeros.R` y córrelo con R instalado, o pégalo en [webR](https://webr.r-wasm.org/latest/), el R del navegador: solo usa `stats` y la serie `AirPassengers`, que vienen con R.

```
# SARIMA(0,1,1)(0,1,1)12 sobre los pasajeros: stats::arima, residuos y autocorrelación
x <- log(AirPassengers)                       # la serie clásica de Box y Jenkins, viene con R
m <- arima(x, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12))
print(m)                                      # ma1 y sma1 con el signo de R: 1 + θ1 B
cat("\nθ =", round(-coef(m)["ma1"], 4), " Θ =", round(-coef(m)["sma1"], 4), " sigma^2 =", round(m$sigma2, 6), " AIC =", round(AIC(m), 2), "\n")
r <- residuals(m)[-(1:13)]                    # se descartan los 13 primeros
print(Box.test(r, lag = 12, type = "Ljung-Box", fitdf = 2))
cat("r12 de los residuos:", round(acf(r, plot = FALSE, lag.max = 12)$acf[13], 3), "\n")
m0 <- arima(x, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 0), period = 12))
r0 <- residuals(m0)[-(1:13)]
cat("sin MA estacional: r12 de los residuos =", round(acf(r0, plot = FALSE, lag.max = 12)$acf[13], 3), " AIC =", round(AIC(m0), 2), "\n")
png("sarima_pasajeros_R.png", 900, 400)
par(mfrow = c(1, 2))
acf(diff(diff(x), 12), lag.max = 26, main = "acf de la diferencia doble")
acf(r, lag.max = 26, main = "acf de los residuos")
dev.off()
```

```
Rscript sarima_pasajeros.R
```

**Qué observar:** que las estimaciones coinciden: Python da $\theta=0{,}4017$, $\Theta=0{,}5567$, $\sigma^2=0{,}001348$ y AIC (*Akaike information criterion*, criterio de información de Akaike, cap. 10) $-483{,}39$, y R da $0{,}4018$, $0{,}5569$, $0{,}001348$ y $-483{,}4$ (la diferencia es del optimizador; el script cambia el signo de `ma.L1` y `ma1` al del curso); que los errores estándar **no** coinciden (`statsmodels` da $0{,}073$ y $0{,}096$ y R $0{,}090$ y $0{,}073$: aproximan la matriz de información de otra manera); que la autocorrelación teórica es $-0{,}346$; $0{,}147$; $-0{,}425$; $0{,}147$ y la muestral $-0{,}341$; $0{,}064$; $-0{,}387$; $0{,}152$, y que los residuos del modelo completo ya no tienen el pico del retardo 12 (Python $r_{12}=-0{,}053$ y R $-0{,}043$; prueba de Ljung-Box, *Ljung-Box test*, que contrasta si los residuos son ruido blanco y se estudia en el [cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html): $Q(12)=8{,}47$ con $p=0{,}583$ en Python y $8{,}60$ con $p=0{,}570$ en R), mientras que **sin la media móvil estacional** el residuo conserva $r_{12}=-0{,}414$ y el AIC sube a $-449{,}98$.

> **En la práctica.** **Dónde vive el SARIMA.** Es una línea base habitual del pronóstico de demanda de corto plazo, en electricidad, en tráfico de telecomunicaciones, en ventas o en llamadas de un centro de contacto: el modelo contra el cual se mide uno más elaborado. En R lo ajustan `forecast` (`Arima`, `auto.arima`) y `fable`; en Python, `statsmodels` (`SARIMAX`, en la forma de espacio de estados del cap. 10) y `pmdarima` (`auto_arima`). Los institutos de estadística desestacionalizan series oficiales con X-13ARIMA-SEATS, que ajusta un SARIMA con atípicos antes de descomponer. Cuando hay más de una estación (por ejemplo, ciclo diario y semanal en el tráfico de una red) el SARIMA de un solo $s$ no alcanza y se usan modelos con regresores de Fourier, **TBATS** (*Trigonometric, Box-Cox, ARMA errors, Trend and Seasonal components*: componentes trigonométricas, transformación de Box-Cox, errores ARMA, tendencia y estación) o Prophet, que quedan fuera de este curso. Dos precauciones: no diferenciar de más ([Proposición 8.2](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-det) muestra el precio) y mirar el correlograma de los residuos ([cap. 11](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html)).

## Ejercicios

**Ejercicio 8.1** ★☆☆. En el modelo de las líneas aéreas con $\theta=0{,}5$ y $\Theta=0{,}8$, calcula $\rho(1)$, $\rho(11)$, $\rho(12)$ y $\rho(13)$ y verifica que $\rho(11)=\rho(1)\rho(12)$.

**Pista.** Usa $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\theta\Theta/[(1+\theta^2)(1+\Theta^2)]$.

**Solución.** $\rho(1)=-0{,}5/1{,}25=-0{,}4$; $\rho(12)=-0{,}8/1{,}64=-0{,}4878$; $\rho(11)=\rho(13)=0{,}4/(1{,}25\cdot1{,}64)=0{,}1951$. El producto $(-0{,}4)(-0{,}4878)=0{,}1951$: coincide.

**Ejercicio 8.2** ★☆☆. Un AR estacional de periodo 12 tiene $\Phi=-0{,}6$. Da $\rho(12)$, $\rho(24)$, $\rho(36)$ y $\phi_{12,12}$, y di qué retardos de la autocorrelación y de la parcial valen cero.

**Pista.** Usa la ecuación [(8.4)](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#eq:st08-sar) y que la parcial de un AR estacional vale $\Phi$ en el retardo 12.

**Solución.** $\rho(12)=-0{,}6$, $\rho(24)=0{,}36$, $\rho(36)=-0{,}216$ (el signo alterna) y $\phi_{12,12}=-0{,}6$. La autocorrelación vale cero en todos los retardos que no son múltiplos de 12, y la parcial vale cero en todos salvo en el 12.

**Ejercicio 8.3** ★☆☆. Expande $(1-0{,}5B)(1-0{,}8B^{12})$ y compáralo con $1-0{,}5B-0{,}8B^{12}$. ¿En qué retardo difieren y cuánto vale el coeficiente que sobra?

**Pista.** Multiplica término por término, como en el cuadro de áreas.

**Solución.** $(1-0{,}5B)(1-0{,}8B^{12})=1-0{,}5B-0{,}8B^{12}+0{,}4B^{13}$. Difieren solo en el retardo 13, donde el multiplicativo tiene $+0{,}4=\theta\Theta$ y el aditivo tiene 0.

**Ejercicio 8.4** ★★☆. Demuestra que $\nabla\nabla_{12}$ anula $x_t=a+bt+s_t$ con $s_{t+12}=s_t$, y que $\nabla_{12}$ deja la constante $12\,b$. ¿Qué es $12\,b$ si $x_t=\log y_t$?

**Pista.** Calcula primero $\nabla_{12}x_t$, que no tiene $s_t$, y después aplica $\nabla$ a una constante.

**Solución.** $\nabla_{12}x_t=b\,t-b(t-12)+s_t-s_{t-12}=12\,b$, constante. $\nabla(12b)=12b-12b=0$. Si $x_t=\log y_t$, $12\,b$ es el crecimiento anual continuo del logaritmo; con la demanda, la media de $\nabla_{12}\log y_t$ es $0{,}0316$ (unos $3{,}2\,\%$ al año).

**Ejercicio 8.5** ★★☆. Con `series.py`, calcula $\nabla\nabla_{12}\log y_t$ de la demanda y su autocorrelación en los retardos 1, 11, 12 y 13. Compara $r_{11}$ y $r_{13}$ con el producto $r_1r_{12}$ y di si el modelo de las líneas aéreas es razonable.

**Pista**

`w = np.log(demanda()).diff().diff(12).dropna()` y `acf(w, nlags=13)` de `statsmodels.tsa.stattools`.

**Solución.** $r_1=-0{,}317$, $r_{11}=0{,}161$, $r_{12}=-0{,}451$, $r_{13}=0{,}163$ con $n=227$ y banda $\pm0{,}130$. El producto $r_1r_{12}=0{,}143$ es cercano a $r_{11}$ y $r_{13}$ (diferencias de $0{,}02$, dentro del error de muestreo), así que la estructura de las líneas aéreas es razonable para proponerla; los demás retardos hasta el 13 tienen poca estructura, aunque tres superan la banda $\pm0{,}130$ ($r_5=-0{,}192$, $r_7=0{,}148$ y $r_{10}=0{,}153$), sin formar el patrón estacional.

**Ejercicio 8.6** ★★★. Demuestra [Proposición 8.3](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-sto): si $X_t=S_t+Z_t$ y $S_t=S_{t-s}+\omega_t$, la diferencia estacional tiene $\rho_W(s)=-1/(2+r)$ con $r=\sigma_\omega^2/\sigma^2$, y deduce que $\Theta=\bigl(2+r-\sqrt{r^2+4r}\bigr)/2$.

**Pista.** Para $\Theta$, resuelve $\Theta^2-(2+r)\Theta+1=0$ y toma la raíz menor que 1.

**Solución.** La primera parte está en la demostración de la proposición. De $(1+\Theta^2)/\Theta=r+2$ sale $\Theta^2-(r+2)\Theta+1=0$, de raíces $\Theta=\bigl[(r+2)\pm\sqrt{(r+2)^2-4}\bigr]/2$ y $(r+2)^2-4=r^2+4r$. El producto de las raíces es 1: la menor es la invertible, $\Theta=\bigl(2+r-\sqrt{r^2+4r}\bigr)/2$. Con $r=1$ da $(3-\sqrt5)/2=0{,}382$; con $r=0$, $\Theta=1$.

**Ejercicio 8.7** ★★★. Demuestra que $(1-\phi B)(1-\Phi B^{s})X_t=Z_t$ es causal si y solo si $|\phi|<1$ y $|\Phi|<1$, y que su polinomio de retardos tiene el término $\phi\Phi B^{s+1}$. ¿Se puede decir lo mismo del modelo aditivo $1-\phi B-\Phi B^s$?

**Pista.** Para el aditivo, prueba $\phi=0{,}6$ y $\Phi=0{,}6$ con $s=12$ y mira el módulo de una raíz real de $1-0{,}6z-0{,}6z^{12}$ en $(0,1)$.

**Solución.** Es un caso particular de [Proposición 8.8](https://aaramirez.github.io/mate-series-de-tiempo/08-modelos-estacionales.html#st08-prop-causal) con $\phi(z)=1-\phi z$ y $\Phi(z)=1-\Phi z$, cuyas raíces son $1/\phi$ y $1/\Phi$: fuera del círculo si y solo si $|\phi|<1$ y $|\Phi|<1$. El producto $(1-\phi B)(1-\Phi B^s)=1-\phi B-\Phi B^s+\phi\Phi B^{s+1}$. Para el aditivo la condición no es esa: $g(z)=1-0{,}6z-0{,}6z^{12}$ vale $1$ en $z=0$ y $-0{,}2$ en $z=1$, así que se anula en algún $z\in(0,1)$ y el proceso no es causal aunque cada coeficiente sea menor que 1 (la suma $|\phi|+|\Phi|$ sí debe ser menor que 1 para garantizarlo).

**Ejercicio 8.8** ★★★. Con los pasajeros (`pasajeros()` de `series.py`), calcula la desviación típica de $\log x_t$, $\nabla_{12}\log x_t$, $\nabla\nabla_{12}\log x_t$ y $\nabla\log x_t$. ¿Cuántas diferencias y de qué tipo quita cada una? ¿Qué te dice el valor de $\nabla_{12}$ promedio?

**Pista.** Con una serie `lp` de pandas: `lp.std()`, `lp.diff(12).std()`, `lp.diff().diff(12).std()` y `lp.diff().std()`; la media de `lp.diff(12)` es el crecimiento anual.

**Solución.** $0{,}4415$; $0{,}0616$; $0{,}0458$; $0{,}1066$. Solo $\nabla$ (sin $\nabla_{12}$) deja la estación y su desviación típica es alta; $\nabla_{12}$ baja mucho; la segunda diferencia baja aún más ($0{,}0616\to0{,}0458$), señal de que la tendencia no es lineal y hace falta $d=1$ además de $D=1$. La media de $\nabla_{12}\log x_t$ es $0{,}1198$: un crecimiento de unos $12{,}7\,\%$ al año.

## Con la IA

### Prompt para la IA: Revisa mi serie estacional

```
Te paso una serie mensual (la pego abajo) y la desviación típica de la serie, de su diferencia estacional y de sus dos diferencias, más los valores de la autocorrelación en los retardos 1, 11, 12 y 13 de la serie diferenciada. Dime, en orden: si una diferencia estacional es suficiente o hace falta además la regular (y con qué argumento numérico); si el patrón de picos en 1, 11, 12 y 13 corresponde al modelo de las líneas aéreas o a otro modelo; qué $\theta$ y $\Theta$ aproximados darían esas autocorrelaciones (con $\rho(1)=-\theta/(1+\theta^2)$ y $\rho(12)=-\Theta/(1+\Theta^2)$); y si un $\Theta$ cercano a 1 sugiere que estoy sobrediferenciando una estación fija.
```

## La idea clave

La estacionalidad es dependencia a distancia $s$. Si la estación es un patrón fijo, la diferencia estacional la sobrediferencia y deja una media móvil estacional con $\Theta=1$, sobre el círculo; si el patrón se va corriendo, deja un $\Theta<1$, y de $\rho_W(12)=-1/(2+r)$ se lee cuánto se corre. Los procesos estacionales puros son los AR y MA de siempre con $B^{s}$ en lugar de $B$: el AR estacional tiene picos que decaen como $\Phi^k$ en 12, 24 y 36 y una parcial que se corta en 12. El modelo multiplicativo $\phi(B)\Phi(B^s)\nabla^d\nabla_s^DX_t=\theta(B)\Theta(B^s)Z_t$ multiplica polinomios, y el producto trae un término cruzado gratis. El modelo de las líneas aéreas tiene cuatro pesos distintos de cero y una autocorrelación calculada completa: $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\rho(13)=\rho(1)\rho(12)$; con los pasajeros, $\hat\theta=0{,}4017$ y $\hat\Theta=0{,}5567$, y la demanda deja el mismo dibujo.

*La estacionalidad es dependencia a distancia $s$, y se modela con los mismos polinomios evaluados en $B^s$.*

## Pruébate

### Pruébate

- **¿Qué le pasa a una estación determinística cuando se le aplica la diferencia estacional?**
  Respuesta: Queda $\nabla_sX_t=Z_t-Z_{t-s}$: una media móvil estacional con $\Theta=1$, con raíz sobre el círculo unidad (no invertible), y autocorrelación $-1/2$ en el retardo $s$.
- **¿Qué dice el valor de $\Theta$ sobre la estación?**
  Respuesta: Qué tan fija es: cerca de 1, casi fija (y la diferencia estacional casi la sobrediferencia); cerca de 0, la estación se mueve mucho. Con $r$ la varianza de la deriva relativa a la del ruido, $r=(1-\Theta)^2/\Theta$.
- **¿Cómo es la autocorrelación y la parcial de $X_t=\Phi X_{t-12}+Z_t$?**
  Respuesta: La autocorrelación vale $\Phi^k$ en el retardo $12k$ y cero en los demás; la parcial vale $\Phi$ en el 12 y cero en todos los demás retardos.
- **¿Qué gana el modelo multiplicativo sobre el aditivo con los mismos parámetros?**
  Respuesta: El término cruzado $\theta\Theta B^{13}$ (la dependencia con el mes anterior del año pasado) sin parámetro nuevo; en la autocorrelación, los picos en 11 y 13.
- **¿En qué retardos es distinta de cero la autocorrelación del modelo de las líneas aéreas y cuánto vale en cada uno?**
  Respuesta: En 1, 11, 12 y 13: $\rho(1)=-\theta/(1+\theta^2)$, $\rho(12)=-\Theta/(1+\Theta^2)$ y $\rho(11)=\rho(13)=\rho(1)\rho(12)$; con $0{,}4017$ y $0{,}5567$, $-0{,}346$; $0{,}147$; $-0{,}425$; $0{,}147$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué son las pruebas de raíces unitarias estacionales de Hylleberg, Engle, Granger y Yoo y qué raíces contrasta cada una?
   Pista: busca «seasonal unit root test Hylleberg Engle Granger Yoo».
2. ¿Qué es un modelo regARIMA (regresión con errores ARIMA)?
   Pista: busca «regARIMA model regression ARIMA errors X-13ARIMA-SEATS».
3. ¿Cómo funcionan los regresores de Fourier o TBATS con dos estaciones o con un periodo no entero, como las 52,18 semanas de un año?
   Pista: busca «multiple seasonality Fourier terms TBATS forecasting».
4. ¿Qué es un modelo de estacionalidad con parámetros que cambian de año en año en espacio de estados?
   Pista: busca «structural time series model basic structural model seasonal component Harvey».

## Para saber más

### Para saber más

- [Forecasting: Principles and Practice (3.ª ed.)](https://github.com/robjhyndman/fpp3) · Hyndman y Athanasopoulos, el libro libre en línea; el repositorio tiene su fuente y el enlace a la versión web, con el SARIMA y ejemplos en R, en inglés
- [SARIMAX en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.tsa.statespace.sarimax.SARIMAX.html) · la clase de la práctica, con seasonal_order
- [arima en R (stats)](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/arima.html) · el ajuste de la práctica con seasonal = list(order, period)
- [AirPassengers](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/AirPassengers.html) · la serie clásica de pasajeros y su origen, en inglés
- [Autoregressive integrated moving average](https://en.wikipedia.org/wiki/Autoregressive_integrated_moving_average) · el ARIMA y su versión estacional, en inglés
- [Box–Jenkins method](https://en.wikipedia.org/wiki/Box%E2%80%93Jenkins_method) · la metodología del ciclo completo, en inglés
- [X-13ARIMA-SEATS](https://www.census.gov/data/software/x13as.html) · el programa del Census Bureau para desestacionalizar con un modelo SARIMA
