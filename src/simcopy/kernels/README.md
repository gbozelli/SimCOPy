# Kernels

Os kernels são as funções que transformam o sinal. Recebem números e vetores e devolvem números e vetores, sem saber de configuração nem de blocos. Cada seção abaixo diz o que um arquivo calcula, de onde vem cada equação e quais escolhas foram feitas. As pastas seguem o caminho do sinal: transmissor ('tx/'), enlace ('link/'), receptor ('rx/') e medida ('measurement/'). Cada kernel tem o nome da física e fica na pasta do lado que o usa; o que serve a mais de um lado fica em 'common/'; e o que usa os dados transmitidos (BER, EVM, GMI e o DSP com os símbolos conhecidos) fica em 'measurement/', que nenhum kernel de bloco importa. Os blocos que a usam ficam em 'components/measurement/' (os medidores) e em 'components/rx/data_aided.py' (o receptor com os símbolos conhecidos, a única exceção no import-linter).

## Convenções

### Envoltória e frequência de referência

A luz de um canal oscila a cerca de 193 THz. Amostrar essa oscilação exigiria uma taxa de centenas de THz. Por isso o simulador guarda só a envoltória complexa A(t), a parte que varia devagar (dezenas de GHz). O campo real é

```math
E(t) = \mathrm{Re}\left\{A(t)\,e^{-i 2\pi \nu_{ref} t}\right\}
```

com ν_ref uma frequência de referência. A envoltória diz como a luz se afasta dessa referência: uma componente exp(−i·2πf·t) na envoltória é luz na frequência ν_ref + f.

Frequências são sempre dadas em relação a essa referência, positivas para o azul (frequência mais alta) e negativas para o vermelho. A FFT do numpy mostra a componente exp(−i·2πf·t) em −f, e por isso a frequência óptica relativa é o eixo da FFT com o sinal trocado. Essa é a convenção do Agrawal [9].

### Exemplo: três canais

Três canais espaçados de 100 GHz, em torno de 193,1 THz: os canais ficam em 193,0, 193,1 e 193,2 THz.

- no transmissor, cada canal é gerado com a referência na sua própria frequência, então a envoltória dele fica centrada em 0 Hz. O sinal guarda onde está essa referência em relação ao centro da banda: −100 GHz, 0 e +100 GHz. Esse desvio é o `reference_offset` do sinal, nunca a frequência absoluta,
- para somar os canais, todos precisam da mesma referência. O multiplexador usa o centro da banda, 193,1 THz, e desloca cada envoltória: o canal de 193,2 THz passa a aparecer em +100 GHz dentro da envoltória total. A referência agora é o próprio centro, e o desvio passa a ser zero,
- o demultiplexador escolhe o canal com um filtro, sem trocar a referência. O canal continua em +100 GHz na envoltória, e o desvio continua zero. No receptor coerente, quem leva o canal para 0 Hz é o oscilador local, sintonizado na frequência do canal.

Nada físico muda nesses passos: a luz do canal continua em 193,2 THz. Só muda a régua, como medir uma altura a partir do chão de cada andar ou a partir do térreo.

## tx/

Transmissor: laser, sinal elétrico, formatação de pulso e modulador.

### laser/

Dois modelos de laser. O de onda contínua ('cw.py') é usado com modulação externa. O de equações de taxa ('rate_equations.py' e 'small_signal.py') é usado na modulação direta, em que a própria corrente do laser carrega a informação. As conversões entre número de partículas e densidade, e de densidade de fótons para potência, ficam em 'core/units.py'.

#### cw.py

O laser de onda contínua tem potência constante, e só a fase varia, por causa do ruído de fase [9]:

```math
E(t) = \sqrt{P} \, \exp\left[i\left(-2\pi\Delta f \, t + \phi(t)\right)\right]
```

P é a potência, Δf o desvio da frequência do laser em relação à do canal (positivo para o azul, e o sinal negativo vem da convenção da envoltória) e φ(t) o ruído de fase.

O ruído de fase é um passeio aleatório: a cada amostra, a fase ganha um incremento gaussiano independente. O tamanho do incremento sai da largura de linha Δν. Um espectro lorentziano de largura Δν tem autocorrelação exp(−πΔν|τ|), e um passeio aleatório gaussiano tem autocorrelação exp(−⟨Δφ²⟩/2). Igualando as duas [9]:

```math
\langle \Delta\phi^2(\tau) \rangle = 2\pi\Delta\nu\,|\tau|
```

Então, num intervalo de amostragem dt, o incremento tem variância 2πΔν·dt. A fase inicial é sorteada uniforme entre 0 e 2π.

Os sorteios são os do gerador, como antes. A soma dos incrementos e a exponencial são feitas amostra a amostra num laço compilado pelo Numba [26], sem os vetores intermediários do numpy, e o campo difere da conta com o numpy só no arredondamento (10⁻¹⁶).

#### rate_equations.py

As equações de taxa descrevem como a corrente injetada vira portadores (elétrons e lacunas) e os portadores viram fótons, num laser de um modo só [9]. Aqui elas estão em densidade, como no notebook do professor [10]:

```math
\frac{dS}{dt} = \left(G - \frac{1}{\tau_p}\right) S + R_{sp}, \qquad
\frac{dN}{dt} = \frac{I}{qV} - G S - \frac{N}{\tau_c}
```

```math
\frac{d\phi}{dt} = \frac{\alpha_H}{2}\left[g_c (N - N_{tr}) - \frac{1}{\tau_p}\right], \qquad
G = g_c (N - N_{tr})(1 - \varepsilon S), \qquad g_c = \Gamma v_g \sigma_g
```

com:

- S e N as densidades de fótons e de portadores,
- I a corrente, q a carga do elétron e V o volume da região ativa,
- τ_p e τ_c os tempos de vida do fóton e do portador,
- G o ganho, que cresce com os portadores acima da transparência (N_tr) e é comprimido pelos próprios fótons (ε, a compressão de ganho),
- R_sp a emissão espontânea que cai no modo do laser,
- α_H o fator de aumento de largura de linha, que liga a variação de portadores à variação de fase [11]. A fase usa o ganho sem compressão, como no Agrawal [9].

O Agrawal escreve as equações em número de partículas. A forma em densidade é a mesma dividida pelo volume V. A potência que sai por uma faceta é P_e = (1/2)·v_g·α_mir·h·f·S·V, com α_mir a perda nos espelhos [9].

##### Estado estacionário

Com corrente constante, nada varia: dS/dt = dN/dt = 0. A primeira equação dá G·S = S/τ_p − R_sp, e levando isso na segunda:

```math
N(S) = \tau_c\left(\frac{I}{qV} + R_{sp} - \frac{S}{\tau_p}\right)
```

Sobra uma equação só, em S. Ela é resolvida pelo método de Brent [12], que procura a raiz num intervalo em que a função troca de sinal: de S = 0, onde dS/dt = R_sp > 0, até o primeiro S em que o ganho deixa de ser positivo, onde dS/dt < 0. Sem emissão espontânea e abaixo do limiar, não há fótons, e N = τ_c·I/(qV).

##### Integração no tempo

O método é o de Euler explícito: a cada passo, a derivada atual vezes o tamanho do passo. Cada intervalo de amostragem é dividido em subpassos iguais, o menor número deles que fica abaixo do passo máximo pedido, e a corrente é interpolada em linha reta entre as amostras. O resultado é guardado só nos instantes da grade, começando no estado inicial.

O Euler é de primeira ordem. O estado estacionário sai exato com qualquer passo, mas a dinâmica (as oscilações de relaxação e o atraso para o laser ligar) tem erro proporcional ao passo.

Vários lasers independentes podem ser integrados juntos, um por linha, para medir estatísticas de conjunto.

##### Ruído (forças de Langevin)

As forças de Langevin representam a emissão espontânea como ruído branco gaussiano somado às equações [9], com ⟨F_i(t)·F_j(t')⟩ = 2·D_ij·δ(t − t'). Em densidade, os coeficientes que importam são o da densidade de fótons e o da fase:

```math
D_{SS} = R_{sp} S, \qquad D_{\phi\phi} = \frac{R_{sp}}{4S}
```

O coeficiente dos portadores e os cruzados são desprezados, como no Agrawal. Num subpasso h, a força integrada é gaussiana com variância 2D·h, e então (método de Euler–Maruyama [13]):

```math
S \to S + \sqrt{2 D_{SS} h}\,\xi_1, \qquad \phi \to \phi + \sqrt{2 D_{\phi\phi} h}\,\xi_2
```

com ξ1 e ξ2 sorteios normais independentes. O incremento é proporcional a √h, e não a h, como acontece com todo ruído branco.

Com poucos fótons, a aproximação gaussiana deixa de valer. Abaixo do limiar há menos de um fóton na cavidade, e um passo de ruído poderia deixar S negativo. Por isso S é limitado a zero depois de cada passo, e o coeficiente da fase usa no mínimo a densidade de fótons da emissão espontânea, R_sp·τ_p, para não dividir por zero.

A largura de linha que resulta desse ruído é a do Agrawal [9, 11]:

```math
\Delta\nu = \frac{R_{sp}(1 + \alpha_H^2)}{4\pi S}
```

#### small_signal.py

Com uma corrente que varia pouco em torno de um valor fixo, as equações de taxa podem ser linearizadas em torno do estado estacionário (N_b, S_b) [9]. As variações δS e δN seguem:

```math
\frac{d\,\delta S}{dt} = -\Gamma_P\,\delta S + a_{SN}\,\delta N, \qquad
\frac{d\,\delta N}{dt} = \frac{\delta I}{qV} - a_{NS}\,\delta S - \Gamma_N\,\delta N
```

```math
a_{SN} = S_b \frac{\partial G}{\partial N}, \qquad
a_{NS} = G_b + S_b \frac{\partial G}{\partial S}, \qquad
\Gamma_P = \frac{R_{sp}}{S_b} - S_b \frac{\partial G}{\partial S}, \qquad
\Gamma_N = \frac{1}{\tau_c} + S_b \frac{\partial G}{\partial N}
```

a_SN diz quanto uma variação de portadores muda os fótons, a_NS o caminho inverso, e Γ_P e Γ_N quanto cada variação se amortece sozinha. O Agrawal descarta os termos proporcionais à compressão de ganho vezes S, o que só vale quando esse produto é pequeno. Aqui eles são mantidos [14], e sem compressão as expressões são as do livro.

Para uma corrente senoidal, δI ∝ exp(+iωt), a resposta é:

```math
\frac{\delta S}{\delta I}(\omega) = \frac{a_{SN}/(qV)}{\Omega_R^2 + \Gamma_R^2 - \omega^2 + 2i\omega\Gamma_R}, \qquad
\Gamma_R = \frac{\Gamma_P + \Gamma_N}{2}, \qquad
\Omega_R^2 = a_{SN} a_{NS} - \frac{(\Gamma_P - \Gamma_N)^2}{4}
```

Ω_R é a frequência das oscilações de relaxação, o pico da resposta, e Γ_R o amortecimento. Se Ω_R² < 0, a resposta é superamortecida: não há pico, mas a fórmula continua valendo.

A banda de 3 dB segue a definição do Agrawal: a frequência em que a amplitude da resposta, |δS(ω)/δS(0)|, cai para 1/2, o que é 3 dB na potência óptica [9]. Com a = Ω_R² + Γ_R²:

```math
\omega_{3dB}^2 = (a - 2\Gamma_R^2) + \sqrt{(a - 2\Gamma_R^2)^2 + 3a^2}
```

Com pouco amortecimento isso dá f_3dB ≈ √3·Ω_R/2π, e a fórmula vale também no regime superamortecido. O Coldren define a banda pela potência elétrica, quando o quadrado da resposta cai à metade, o que dá uma frequência menor, ≈ 1,55·Ω_R/2π [14].

### driver.py

O sinal elétrico do transmissor IMDD é NRZ: cada nível fica constante durante o símbolo inteiro. Depois ele passa por um passa-baixas de Bessel ('filters.py'), e não por um filtro de Nyquist, como foi dito em aula.

Os níveis ficam entre 0 e 1, igualmente espaçados: 0 e 1 no OOK, e 0, 1/3, 2/3 e 1 no PAM4. Os bits de cada símbolo escolhem o nível pelo código de Gray (`pam_drive_levels`, em 'common/mapping.py') (no PAM4: 00, 01, 11 e 10, do mais baixo ao mais alto). Assim, um erro para o nível vizinho troca um bit só.

A janela de simulação é arredondada para uma potência de 2 e pode ter mais amostras que os símbolos. Nesse caso, o último nível é mantido até o fim, e essas amostras ficam fora da medida.

### pulse_shaping.py

No transmissor coerente, cada símbolo vira um impulso, e o trem de impulsos passa por um filtro que dá forma aos pulsos, como no código do professor [15]. O filtro é o cosseno levantado [17], com r o fator de excesso de banda (roll-off) e R_s a taxa de símbolos:

```math
H(f) = \begin{cases}
1, & |f| \le \frac{(1 - r)R_s}{2} \\
\frac{1}{2}\left\{1 + \cos\left[\frac{\pi}{rR_s}\left(|f| - \frac{(1 - r)R_s}{2}\right)\right]\right\}, & \frac{(1 - r)R_s}{2} < |f| < \frac{(1 + r)R_s}{2} \\
0, & \text{acima}
\end{cases}
```

O espectro é plano no meio e cai em forma de cosseno nas bordas. As cópias desse espectro, espaçadas de R_s, somam uma constante (critério de Nyquist). Por isso o sinal vale exatamente o símbolo no centro de cada símbolo, sem interferência dos vizinhos. Entre os centros, o sinal passa dos níveis da constelação. Cada impulso é multiplicado pelo número de amostras por símbolo, para compensar a média que o filtro faz e o sinal valer o símbolo no centro.

O transmissor do VPI usa a raiz do cosseno levantado [16]. Com ela, o critério de Nyquist só vale depois do filtro casado do receptor, que tem a mesma resposta: as duas raízes juntas dão o cosseno levantado.

### modulator.py

O modulador de Mach-Zehnder (MZM) divide a luz em dois braços, muda a fase de cada um com uma tensão e junta os dois de novo. A tensão V_j dá a fase φ_j = πV_j/V_π, com V_π a tensão que dá meia volta de fase [9, seção 10.1.2]:

```math
A_t = A_i\left(a_1 e^{i\phi_1} + a_2 e^{i\phi_2}\right)
```

a_1 e a_2 são as amplitudes dos braços. Com as duas iguais a 1/2, essa é a Eq. 10.1.3 do Agrawal. Amplitudes diferentes representam uma perda diferente em cada braço, como no código do professor [15].

No push-pull, os dois braços recebem a mesma tensão com sinais opostos, mais uma polarização V_b dividida entre eles: V_1 = v − V_b/2 e V_2 = −v + V_b/2. As fases se cancelam na soma, a saída não tem chirp (variação de frequência), e o campo fica [9, Eq. 10.1.4–10.1.5]:

```math
t(v) = \cos\left[\frac{\pi(2v - V_b)}{2V_\pi}\right]
```

O Agrawal põe a polarização num braço só, o que só acrescenta uma fase constante. A forma simétrica é a do professor.

O modulador em quadratura (IQ) põe um MZM em push-pull em cada braço de um interferômetro externo: um braço carrega a parte em fase (I) e o outro a quadratura (Q) [9, Fig. 10.3]:

```math
A_t = \frac{1}{2}\left[t(v_I) + g_Q\,e^{i\theta}\,t(v_Q)\right]A_i
```

O 1/2 vem da divisão e da recombinação no interferômetro externo, e o professor usa o mesmo fator. θ é a defasagem entre os braços, π/2 no modulador ideal. O sinal dela só precisa combinar com o receptor. g_Q é o ganho do braço Q em relação ao I, que representa o desbalanço entre os braços (1 sem desbalanço).

Em push-pull, as fases dos braços são opostas, ±φ, e t = a_1·e^{iφ} + a_2·e^{−iφ} = (a_1 + a_2)·cos φ + i·(a_1 − a_2)·sen φ. No código, `iq_field` faz essa conta amostra a amostra num laço do Numba [26], com um seno e um cosseno por braço no lugar de duas exponenciais complexas e sem os vetores intermediários. O campo difere da conta com o numpy só no arredondamento (10⁻¹⁶).

#### Pré-distorção

O MZM não é linear: o campo segue um seno da tensão. Polarizado no nulo (V_b = V_π), o campo é sin(πv/V_π). Aplicando a tensão

```math
v = \frac{V_\pi}{\pi}\arcsin(d\,s)
```

o seno e o arco-seno se cancelam, e o campo fica exatamente d·s: proporcional ao sinal s, que vai de −1 a 1. d, entre 0 e 1, é a excursão, a fração da faixa do modulador que o sinal ocupa. É a pré-distorção do transmissor do VPI [16].

## link/

Enlace: fibra, amplificador e multiplexação.

### fiber/

A fibra: a SSFM ('ssfm.py') e a birrefringência que ela usa ('birefringence.py').

#### ssfm.py

A equação de propagação na fibra tem uma parte linear (atenuação e dispersão) e uma não linear (efeito Kerr: o índice de refração depende da potência). A parte linear é simples de resolver na frequência, e a não linear no tempo. O método de Fourier de passo dividido (SSFM) alterna as duas em passos curtos. Ele é simétrico: meio passo linear, um passo não linear inteiro e outro meio passo linear [6].

O passo linear, na frequência:

```math
\tilde{A} \to \tilde{A} \, \exp\left[\left(-\frac{\alpha}{2} + \frac{i\beta_2}{2}\omega^2 - \frac{i\beta_3}{6}\omega^3\right)\frac{\Delta z}{2}\right]
```

com α a atenuação, β2 a dispersão de velocidade de grupo, β3 a inclinação da dispersão e Δz o tamanho do passo.

O passo não linear, no tempo:

```math
A \to A \, \exp\left(i \gamma \, \tfrac{8}{9} \, |A|^2 \, \Delta z_{nl}\right)
```

com γ o coeficiente não linear. A fase cresce com a potência |A|², somando as duas polarizações. O fator 8/9 vem da equação de Manakov [7]: ao longo da fibra, a polarização é embaralhada muito mais rápido do que a não linearidade age, e a média sobre todas as polarizações dá 8/9. O fator vale também para um sinal de uma polarização só, porque quem embaralha a polarização é a fibra, não o sinal. O fator 1 (equação escalar) só vale numa fibra que mantém a polarização, e pode ser pedido ao kernel.

O tamanho de cada passo é escolhido para que a fase não linear em um passo não passe de um limite (meio grau no padrão de `SimulationConfig.ssfm_max_phase_change_deg`) [8].

##### Método do erro local

Com `local_error`, o passo deixa de sair da fase não linear e passa a sair do erro de cada passo [8]. De um ponto z, um passo grosso de 2h e dois passos finos de h chegam a z + 2h, e o erro relativo entre os dois caminhos é comparado com a tolerância δ_G:
- maior que 2·δ_G: o trecho é descartado e refeito com h pela metade,
- entre δ_G e 2·δ_G: o trecho é aceito, e o próximo h é dividido por 2^(1/3),
- menor que δ_G/2: o trecho é aceito, e o próximo h é multiplicado por 2^(1/3),
- entre δ_G/2 e δ_G: o trecho é aceito, e h fica igual.

O campo aceito é (4/3)·u_f − (1/3)·u_g, que cancela o termo principal do erro (extrapolação de Richardson). Cada trecho de 2h custa três passos em vez de dois.

Com PMD, o DGD do trecho é aplicado uma vez, no começo, igual nos dois caminhos, para não entrar na diferença entre eles, e a rotação só é sorteada depois de o trecho ser aceito.

No ponto de referência do 400ZR (125 km, 2^14 símbolos), o método do erro local é mais lento que o critério da fase na precisão de hoje, e só fica mais rápido com precisão bem maior. Por isso o critério da fase continua sendo o padrão.

##### Metades lineares juntas

Cada passo é simétrico: uma metade é linear, no centro passo não linear inteiro e outra metade linear [6]. Entre a segunda metade linear de um passo e a primeira do passo seguinte não há passo não linear, então a volta ao tempo e a ida à frequência entre elas se cancelam, e as duas são aplicadas em seguida, sem sair da frequência. De forma mais didática:

<p align="center">
  <img src="https://github.com/user-attachments/assets/7bff9fc1-aa0c-45a9-9847-f9bf6281982c" alt="Diagrama SSFM" width="300">
  <br>
  <em>Agrawal, Nonlinear Fiber Optics 6th Edition, 2019</em>
</p>

A rotação da PMD, que fica entre as duas, não depende da frequência e também é feita ali [7]. O campo só volta ao tempo nas posições pedidas e no fim da fibra. Assim cada passo tem uma FFT e uma inversa, em vez de duas de cada, e as duas polarizações vão numa chamada só.
Por isso o passo seguinte é escolhido com o campo no ponto médio do passo anterior, logo depois do passo não linear, com a potência corrigida pela atenuação da metade linear que ainda falta, e não com o campo no começo do passo [8]. Essa é uma escolha daqui: a diferença está dentro do erro do próprio método.
O passo também é arredondado para baixo numa escala geométrica, o passo máximo dividido por 2^(k/8). Assim passos seguidos se repetem, e o operador linear de um passo, que custa mais que uma FFT, é calculado uma vez só para eles. O passo nunca fica maior que o do critério da fase, então a precisão não piora.

##### Comprimento efetivo do passo não linear

A potência usada no passo não linear é a do meio do passo, porque ele vem depois de meio passo linear. Mas a atenuação continua agindo durante o passo: a potência é maior no começo e menor no fim. Integrando a atenuação ao longo do passo, de −Δz/2 a Δz/2, o comprimento que entra na fase não linear é:

```math
\Delta z_{nl} = \int_{-\Delta z/2}^{\Delta z/2} e^{-\alpha s} \, ds = \frac{2\sinh(\alpha\Delta z/2)}{\alpha} \approx \Delta z \left(1 + \frac{(\alpha\Delta z)^2}{24}\right)
```

no lugar de Δz. É a mesma ideia do comprimento efetivo L_eff = (1 − e^(−αL))/α da SPM, aplicada a um passo [6]. Sem dispersão, a SPM sai exata. Com dispersão, a precisão continua de segunda ordem, mas o erro fica menor. Sem essa correção, passos longos erravam a fase não linear.

##### Sinal do termo de β3

A constante de propagação β(ω) tem o termo (β3/6)·(Δω)³, com Δω a frequência óptica em relação à referência [6]. O eixo da FFT é a frequência óptica com o sinal trocado (ver Convenções). Nessa troca, termos pares em ω, como o de β2, não mudam, e termos ímpares, como o de β3, trocam de sinal. Por isso o termo de β3 aparece com sinal negativo.

##### Precisão simples

Com `precision = "single"`, o campo, os operadores lineares e a rotação da PMD ficam em complex64, e a FFT é a do scipy ('core/fft.py'). A do numpy aceita complex64, mas calcula em precisão dupla e devolve em simples, sem ganho de tempo. Com o campo (2, 2^19), uma FFT e uma inversa caem de 58 para 33 ms, e a parte não linear de 25 para 18 ms. Em precisão dupla nada muda, e a FFT continua a do numpy, para o resultado ser o mesmo de antes.

O erro de arredondamento da precisão simples (cerca de 10⁻⁷ por operação) se acumula a cada passo. Com o critério da fase, o desvio do campo em relação à precisão dupla fica entre 10⁻⁶ e 10⁻⁴, de 4 a 1000 vezes abaixo do que muda ao cortar a fase máxima por passo pela metade. A energia, sem perdas, deriva cerca de 10⁻⁷ por passo (3·10⁻⁴ em alguns milhares de passos). Com o método do erro local, a estimativa do erro de cada passo chega ao nível do arredondamento, e o desvio fica perto de 4·10⁻⁴ mesmo com tolerância de 10⁻⁵: a precisão simples não combina com tolerâncias abaixo de ~10⁻³.

O passo sai da potência de pico, que muda um pouco com a precisão. Quando ela cai perto da fronteira entre dois passos, a sequência de passos muda e, com PMD, o sorteio da rotação também: é outra realização da PMD, com a mesma estatística.

O campo volta para complex128 na saída do bloco da fibra ('components/link/fiber.py'), e o resto da cadeia segue em precisão dupla. A fibra é quase todo o tempo de uma simulação com enlace (92% no 400ZR), então o ganho de levar o resto para complex64 seria pequeno.

##### GPU

Com `device = "gpu"`, o laço do SSFM roda no CuPy ('core/device.py'): o campo e a frequência vão para a placa no começo da fibra, os operadores lineares e a parte não linear são calculados lá, e o campo volta para o processador no fim (e em cada posição pedida). O sorteio da PMD continua no processador, com o mesmo gerador, e só a matriz 2×2 vai para a placa.

Os outros filtros na FFT também vão para a GPU com `device = "gpu"` (`filter_in_frequency`, em 'core/device.py'): os passa-baixas elétricos ('common/filters.py'), os filtros ópticos do mux e do demux ('link/wdm.py'), a compensação da dispersão e o filtro casado ('components/rx/dsp.py') e a reamostragem do ADC ('rx/adc.py'). Cada um leva o sinal para a placa, faz a FFT, o produto e a inversa, e traz o resultado de volta; o resto do bloco continua no processador. Em precisão dupla, o resultado fica a 10⁻¹³ do processador. Os sorteios não mudam.

No 400ZR com 4 canais e 2¹⁶ símbolos, com a fibra na GPU em precisão simples e os estágios em sequência (`threads = 1`), os tempos somados dos quatro canais caem de 3,64 para 2,54 s no receptor (front-end), de 0,81 para 0,44 s na compensação da dispersão, de 0,67 para 0,33 s no demux, de 0,85 para 0,52 s no mux e de 4,33 para 3,21 s no modulador; a simulação, de 25,3 para 21,7 s. O ganho é menor que o da FFT porque o sinal vai e volta da placa a cada filtro, e a resposta de Bessel dos passa-baixas continua calculada no processador. O SNR dos quatro canais não muda nas quatro casas decimais.

Numa GeForce GTX 1650, com o campo (2, 2²²) do 400ZR completo e 125 km a 0 dBm, a fibra leva 56,6 s no processador em precisão dupla, 37,0 s em simples, 5,3 s na GPU em dupla e 1,6 s na GPU em simples. As GeForce fazem contas em precisão dupla a 1/32 da velocidade da simples, mas o SSFM é limitado pela memória, e a dupla na GPU fica só 3 vezes mais lenta que a simples.

Na GPU em precisão dupla, o campo fica a 10⁻¹³ do calculado no processador. Em simples, valem os mesmos cuidados da seção anterior: a FFT da placa arredonda diferente da do processador, e uma mudança na sequência de passos leva o desvio para perto do erro do passo (num caso de 125 km a 30 mW, 0,015 contra 0,023 ao cortar a fase máxima pela metade).

##### FFT no processador

Com o campo (2, N), a FFT de cada polarização é independente. Com `threads` > 1, as duas vão em threads separadas ('core/fft.py'), e o resultado não muda, bit a bit: cada linha passa pela mesma FFT. A FFT do numpy (pocketfft) usa um núcleo só, e o parâmetro `workers` da FFT do scipy não deu ganho nesta máquina. O ganho das threads é pequeno porque, com 2²² amostras, a FFT é limitada pela memória, e não pelas contas.

Com `fft = "mkl"`, a FFT é a do Intel MKL [27], pelo pacote mkl_fft (opcional, `pip install -e ".[mkl]"`), que usa os núcleos por conta própria. O resultado muda no arredondamento: depois de 125 km, o campo fica a 7·10⁻¹⁴ do calculado com o numpy em precisão dupla. Como na precisão simples, quando o passo cai perto da fronteira entre dois, a sequência de passos pode mudar, e com PMD o sorteio também. Por isso o padrão continua "numpy". A FFTW também foi medida (pyFFTW): com o planejamento FFTW_MEASURE e 4 threads, ela fica de 1,5 a 2 vezes mais rápida que o MKL, mas o plano de cada tamanho leva de 20 a 40 s, e a licença da FFTW é a GPL, que não combina com a MIT do projeto.

Num Core i5-11300H (4 núcleos), com o campo (2, 2²²), 125 km e 10 dBm, a fibra leva:

| precisão | numpy, 1 thread | numpy, 2 threads | MKL |
|---|---|---|---|
| dupla | 300 s | 263 s | 225 s |
| simples | 184 s | 151 s | 130 s |

Os tempos foram medidos com outra simulação rodando ao mesmo tempo, e servem para comparar as colunas. Uma FFT e uma inversa sozinhas, com o campo (2, 2²²), levam 528 ms no numpy, 454 ms com duas threads e 297 ms no MKL, em precisão dupla, e 347, 202 e 131 ms em simples. O resto do passo (a parte não linear e os produtos pelos operadores) não muda, e o ganho na fibra é menor que o da FFT.

#### birefringence.py

A fibra real não é perfeitamente circular. As duas polarizações viajam com velocidades um pouco diferentes (birrefringência), e o eixo dessa diferença muda ao longo da fibra, de forma aleatória. O efeito acumulado é a dispersão dos modos de polarização (PMD): um atraso entre as polarizações, o DGD (atraso diferencial de grupo).

O modelo divide a fibra em seções de comprimento L_c, o comprimento de correlação. Dentro de uma seção, a birrefringência é fixa. De uma seção para a outra, a orientação é sorteada de novo, com uma matriz de Jones aleatória.

##### Sorteio da rotação

O sorteio precisa tratar todas as rotações de polarização por igual (medida de Haar em SU(2)), senão alguns estados de polarização ficariam mais prováveis que outros. Toda matriz de rotação de polarização equivale a um ponto (q0, q1, q2, q3) com q0² + q1² + q2² + q3² = 1, um ponto numa esfera em quatro dimensões. Quatro sorteios gaussianos independentes, divididos pela norma, dão um ponto uniforme nessa esfera, porque a gaussiana não tem direção preferida [2, 3]. Escrevendo o ponto como (cos θ, a·sin θ), com a o eixo da rotação e θ o ângulo, a matriz é [1]:

```math
U = \cos\theta \, I - i \sin\theta \, (a_1 \sigma_x + a_2 \sigma_y + a_3 \sigma_z)
```

com σ as matrizes de Pauli.

##### Atraso entre polarizações

As fronteiras entre seções ficam nos múltiplos de L_c, e uma nova rotação é sorteada a cada passo do SSFM que cruza pelo menos uma fronteira. O número de seções não é calculado antes: ele resulta dos passos.

O DGD de cada passo depende do tamanho do passo em relação a L_c [4, 5]. Dentro de uma seção, o atraso cresce linearmente com o comprimento. Entre seções, como as orientações são independentes, os atrasos se somam como num passeio aleatório e crescem com a raiz do comprimento:

```math
\Delta\tau = D_{PMD} \, \frac{\Delta z}{\sqrt{\max(\Delta z, L_c)}}
```

com D_PMD o coeficiente de PMD da fibra.

O coeficiente é definido pelo DGD rms: depois de um comprimento L, o DGD rms da fibra é D_PMD·√L. O DGD segue a distribuição de Maxwell, em que o médio é √(8/(3π)) ≈ 0,921 do rms, e folhas de dados de fibra, o BIFROST e Gordon e Kogelnik [5] definem o coeficiente pelo DGD médio. Um valor tirado de uma folha de dados passa para a convenção do simcopy multiplicado por √(3π/8) ≈ 1,085, com `pmd_mean_to_rms` de 'core/units.py'; sem isso, o DGD médio simulado sai 8% menor que o da fibra.

Um passo maior que L_c cruza várias fronteiras, mas recebe uma rotação só. O DGD dele é D_PMD·√Δz, o valor rms das várias seções que ele cobre. Então, com passos maiores que L_c, o número de seções independentes é o número de passos. Com poucas seções, o DGD total não tem a distribuição maxwelliana esperada, e por isso o bloco da fibra limita o passo a um décimo do comprimento quando há PMD.

O DGD é aplicado na frequência, adiantando uma polarização e atrasando a outra em metade do atraso:

```math
\tilde{A}_x \to \tilde{A}_x \, e^{-i\omega\Delta\tau/2}, \qquad \tilde{A}_y \to \tilde{A}_y \, e^{+i\omega\Delta\tau/2}
```

A rotação é aplicada no tempo.

### polarization.py

As matrizes de Jones do divisor e do combinador de feixe por polarização. O campo é primeiro levado aos eixos do componente, girados de θ, e depois passa pela matriz das portas, com o vazamento ε da razão de extinção (ER, em dB) e a transmissão t da perda de inserção (IL, em dB):

```math
R(\theta) = \begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}, \qquad
M = t \begin{pmatrix} 1 & \varepsilon \\ \varepsilon & 1 \end{pmatrix}, \qquad
\varepsilon = 10^{-\mathrm{ER}/20}, \quad t = 10^{-\mathrm{IL}/20}
```

O divisor aplica M R ao campo, e o combinador aplica Rᵀ M às portas. Com ER infinito e IL nula, M é a identidade, e o combinador desfaz o divisor de mesmo ângulo.

### amplifier.py

Amplificador concentrado: a saída é o campo multiplicado por √G mais a emissão espontânea amplificada (ASE), um ruído branco gaussiano em toda a banda da simulação, como no professor [15]. A densidade da ASE em cada polarização e a figura de ruído são [9, Eq. 7.2.11 e 7.2.15]:

```math
S_{ASE} = n_{sp}\,h\nu\,(G - 1), \qquad F_n = 2n_{sp}\left(1 - \frac{1}{G}\right) + \frac{1}{G}
```

com G o ganho, hν a energia de um fóton e n_sp o fator de emissão espontânea, que mede quão incompleta é a inversão de população (1 no ideal). A configuração dá a figura de ruído, e n_sp sai da Eq. 7.2.15 invertida:

```math
n_{sp} = \frac{G F_n - 1}{2(G - 1)}
```

Com ganho alto, isso fica perto de F_n/2, a aproximação usada pelo professor. Com ganho 1 não há ASE, e n_sp não é definido.

A ASE é despolarizada: entra igual nas duas polarizações, com potência total 2·S_ASE·Δν numa banda Δν [9, Eq. 7.4.1]. Por isso um campo de uma polarização sai com duas, com a segunda vazia antes do ruído. Em cada polarização, o ruído é gaussiano circular (igual na parte real e na imaginária), com potência S_ASE vezes a taxa de amostragem. O professor usa ruído uniforme.

### wdm.py

O multiplexador soma os canais, cada um deslocado para a sua frequência, e o demultiplexador é um filtro óptico passa-banda centrado no canal escolhido, como no código do professor [15]. Deslocar um canal de Δf é multiplicar a envoltória por exp(−i·2πΔf·t) (ver Convenções).

Há dois filtros. O retangular deixa passar tudo entre f_c − B/2 e f_c + B/2 e corta o resto, com f_c o centro e B a banda. O supergaussiano tem bordas suaves:

```math
H(f) = \exp\left[-\frac{\ln 2}{2}\left(\frac{2(f - f_c)}{B}\right)^{2n}\right]
```

Nas bordas, a potência cai à metade, então a banda de 3 dB é B. A ordem n controla a inclinação das bordas: n = 1 é a gaussiana, e com n alto ele se aproxima do retangular.

Com o filtro centrado no canal m, o que chega ao receptor é o canal mais o que vaza dos outros canais pelas bordas do filtro, a diafonia linear [9, Eq. 6.3.1]:

```math
P = P_m + \sum_{n \ne m} |H(f_n - f_m)|^2 P_n
```

O canal do meio tem vizinhos dos dois lados e recebe mais vazamento que os das pontas.

## rx/

Receptor: fotodiodo, híbrida, ADC e o DSP cego.

### photodiode.py

O fotodiodo p-i-n converte potência óptica em corrente, somando as duas polarizações: I = R·(|A_x|² + |A_y|²) + I_d, com R a responsividade e I_d a corrente de escuro [9, Eq. 4.1.1]. Ele acrescenta dois ruídos [9, Eq. 4.4.5 e 4.4.9]:

```math
\sigma_s^2 = 2q(I_p + I_d)\,\Delta f, \qquad \sigma_T^2 = \frac{4k_BT}{R_L}F_n\,\Delta f
```

O ruído de disparo (σ_s) vem da chegada aleatória dos fótons e cresce com a corrente. O térmico (σ_T) vem do resistor de carga R_L na temperatura T, com F_n a figura de ruído do amplificador elétrico. Δf é a banda equivalente de ruído do receptor ('filters.py').

O ruído é somado amostra a amostra antes do filtro do receptor, como no professor [15] e no Agrawal [9, Eq. 4.4.4]:

```math
i(t) = h(t) * \left[R\,P(t) + n_s(t) + n_T(t)\right]
```

A grade amostra ruído branco entre −f_s/2 e +f_s/2, com f_s a taxa de amostragem. A densidade usada no livro é a unilateral, que conta só as frequências positivas. Espalhada também nas negativas, ela vale metade (a bilateral). A variância por amostra é a densidade bilateral vezes f_s: q·I(t)·f_s no disparo, com a corrente de cada instante, e 2·k_B·T·F_n·f_s/R_L no térmico. Depois do filtro, sobra a densidade unilateral vezes Δf, como nas fórmulas acima.

Os números gaussianos saem do gerador como antes, um por amostra. A variância, a raiz e o produto são feitos num laço do Numba [26], com as contas na mesma ordem do numpy, e o ruído sai igual, bit a bit.

### hybrid.py

No receptor coerente, o sinal é misturado com um laser local, o oscilador local (LO), e o fotodetector mede o batimento entre os dois. Com um fotodetector só, o batimento vem misturado com as potências de cada um [9, Eq. 4.5.3]. No receptor balanceado, dois fotodetectores recebem combinações opostas [9, Eq. 10.2.4]:

```math
I_\pm = \frac{1}{2}R\,(P_s + P_{LO}) \pm R\sqrt{P_s P_{LO}}\cos(\omega_{IF}t + \phi)
```

com ω_IF a diferença de frequência entre o sinal e o oscilador local e φ a diferença de fase. A diferença I+ − I− cancela as potências e deixa só o batimento.

A híbrida de 90° tem quatro saídas, e com quatro fotodiodos recupera a parte real e a imaginária do produto do sinal pelo conjugado do oscilador local [9, seção 8.7.3, Fig. 8.39]. As saídas são as do professor [15]:

```math
A_{1,2} = \frac{A_s \pm A_{LO}}{2}, \qquad A_{3,4} = \frac{A_s \pm iA_{LO}}{2}
```

A soma das quatro potências é a soma das potências de entrada, sem perda, e:

```math
|A_1|^2 - |A_2|^2 = \mathrm{Re}(A_s A_{LO}^*), \qquad |A_3|^2 - |A_4|^2 = \mathrm{Im}(A_s A_{LO}^*)
```

Então a corrente em fase mais i vezes a em quadratura é R·A_s·conj(A_LO): o campo do sinal, com a fase medida em relação ao oscilador local. A conta vale para envoltórias e não depende da convenção da portadora. Um oscilador local deslocado para o azul faz a constelação girar no sentido positivo.

No receptor coerente, as quatro correntes saem de `hybrid_photocurrents`: as saídas da híbrida e as potências são calculadas amostra a amostra num laço do Numba [26], sem guardar as quatro saídas ópticas. As correntes diferem das de `hybrid_90` seguida de `photocurrent` só no arredondamento (10⁻¹⁶).

Com esses laços (o modulador IQ, o laser, a híbrida com os fotodiodos e o ruído do receptor), no 400ZR com 4 canais e 2¹⁶ símbolos, na GPU em precisão simples e com `threads = 1`, o modulador cai de 3,21 para 2,06 s e o front-end do receptor de 2,54 para 1,42 s (somados os canais), e a simulação de 21,7 para 19,4 s. Os laços não usam as threads do Numba: liberam o interpretador (`nogil`), e os canais rodam ao mesmo tempo nas threads da simulação ('pipelines/runner.py'). Com as threads padrão, o 400ZR nessas condições caiu de 15,9 s na main para 12,7 s com as três mudanças (FFT da fibra, filtros na GPU e estes laços). O SNR não muda nas quatro casas decimais.

### adc.py

O conversor analógico-digital amostra o sinal e quantiza cada amostra, separando a parte real e a imaginária. No VPI, ele amostra a 2 amostras por símbolo, com 12 bits, em faixa simétrica [16]. O documento do VPI não diz em que escala a corrente chega ao conversor, então o fundo de escala é dado em múltiplos do valor rms de cada parte, como um controle de ganho ideal (dúvida 65).

O quantizador é uniforme e simétrico. Com b bits e faixa de −F a +F, são 2^b níveis de largura Δ = 2F/2^b, cada valor levado ao centro do seu intervalo. O que passa de ±F é ceifado. Sem ceifamento, o erro de quantização é uniforme entre −Δ/2 e +Δ/2, com variância Δ²/12, e para um sinal de valor rms s [18]:

```math
\mathrm{SQNR} = 6{,}02\,b + 4{,}77 - 20\log_{10}\frac{F}{s} \ \ \mathrm{dB}
```

Cada bit a mais ganha 6 dB. A fórmula só vale sem ceifamento: num sinal gaussiano com F = 4s, o erro do ceifamento já supera o de quantização com 12 bits.

Quando a taxa da grade não é um múltiplo da taxa do conversor, as amostras não caem em cima das da grade, e o conversor reamostra o sinal pela FFT (`resample`): o espectro da janela inteira é cortado na metade da nova taxa e volta ao tempo com o novo número de amostras. A janela e o instante da primeira amostra não mudam. É exato para um sinal limitado em banda abaixo da metade da taxa de saída, o que vale depois do filtro do fotodiodo, e o que passa dessa banda é descartado, como faria um filtro anti-aliasing ideal.

### dsp.py

Processamento digital do receptor coerente. O receptor conhece o comprimento e a dispersão verdadeiros do enlace (decisão D-7). Há duas cadeias:

- com os símbolos transmitidos conhecidos, para que a medida veja a física do enlace, sem a convergência de um algoritmo adaptativo no meio,
- cega, sem os símbolos, como o DSP de um receptor real e do VPI.

Só a cega fica aqui. A com os símbolos conhecidos faz parte da medida, em 'measurement/data_aided.py'.

#### Compensação de dispersão

No receptor coerente, a dispersão é desfeita no processamento digital, porque a corrente guarda a fase do campo [9, seção 8.7.3]. A fibra multiplica o espectro por exp[(i/2)·β2·L·ω² − (i/6)·β3·L·ω³], com L o comprimento (mesmos sinais de 'ssfm.py'), e o receptor multiplica pelo inverso.

O oscilador local leva o canal para 0 Hz, deslocando todo o espectro pelo desvio do canal (mais o desvio do próprio oscilador). A compensação precisa usar a frequência que cada componente tinha na fibra, então desfaz esse deslocamento antes de calcular a fase. Isso também tira o atraso de grupo de um canal fora do centro da banda.

#### Desvio de frequência pela quarta potência

O oscilador local nunca está exatamente na frequência do sinal, e a constelação gira com a diferença. Numa constelação que se repete a cada 90° (QPSK, 16QAM), elevar o sinal à quarta potência apaga a modulação em parte e deixa uma raia no espectro em 4 vezes o desvio [20, 21]. O pico do espectro da quarta potência, somado nas polarizações, é procurado numa faixa de frequências e refinado por uma parábola nos três pontos em torno dele. O desvio sai positivo quando o sinal gira no sentido positivo.

No 16QAM a raia é fraca, e o ruído de fase a alarga. Em 2026-11-15, ela ficou entre 7 e 84 vezes acima da mediana do espectro, conforme a semente, e errou com 2^13 símbolos. Por isso a cadeia com os símbolos conhecidos não depende dela.

#### Cadeia cega

Nada aqui usa os símbolos transmitidos. O Agrawal diz que a rotação de polarização da fibra pode ser desfeita a partir do próprio sinal, com o algoritmo de módulo constante [9, seção 8.7.3], mas não traz os algoritmos, e o documento do VPI só lista os blocos. O VPI usa, nesta ordem: compensação de dispersão, equalizador adaptativo com 7 coeficientes a 2 amostras por símbolo, separação de polarização no espaço de Stokes, recuperação de relógio, desvio de frequência e busca cega de fase com 64 ângulos [16]. O professor faz a busca cega de fase em blocos de 16 símbolos, com 21 ângulos [15].

Aqui, a ordem é:

1. separação das polarizações pelo espaço de Stokes,
2. equalizador adaptativo, primeiro pelo módulo constante e depois dirigido por raio,
3. desvio de frequência e busca cega de fase,
4. ajustes dirigidos por decisão, repetidos algumas vezes.

A separação por Stokes vem antes do equalizador, e não depois como no VPI, porque assim o equalizador já começa perto da resposta. Medido com DP-16QAM (8192 símbolos, rotação SU(2) aleatória, SNR de 20 dB, 8 sementes) e uma passada só do equalizador: EVM médio de 0,106 com Stokes antes, 0,113 com o equalizador antes e 0,114 sem Stokes; o pior caso cai de 0,125 para 0,109. No QPSK, e com as 4 passadas do padrão, as três ordens dão o mesmo resultado.

Sem os dados, três coisas ficam sem resposta: qual saída é qual polarização, o atraso em símbolos e um giro da constelação de um múltiplo da sua simetria (90° no QPSK e no 16QAM). Quem resolve é a medida, em 'measurement/coherent.py'.

##### Espaço de Stokes

O vetor de Stokes descreve a polarização de cada amostra por três números:

```math
S_1 = |E_x|^2 - |E_y|^2, \qquad S_2 = 2\,\mathrm{Re}(E_x E_y^*), \qquad S_3 = -2\,\mathrm{Im}(E_x E_y^*)
```

Num sinal com duas polarizações independentes, os vetores de Stokes das amostras se espalham em torno de um plano que passa pela origem. A normal desse plano aponta para os dois estados de polarização transmitidos [24]. Ela é a direção de menor espalhamento: o autovetor de menor autovalor da covariância dos vetores de Stokes. O estado de polarização que tem esse vetor de Stokes é (cos χ, sin χ·e^(iδ)), com

```math
\cos 2\chi = n_1, \qquad \delta = \mathrm{atan2}(n_3, n_2)
```

e a matriz aplicada leva esse estado para a polarização X do receptor. Ela não corrige a fase entre X e Y nem a PMD, que ficam com o equalizador.

##### Equalizador adaptativo

O equalizador ajusta seus coeficientes símbolo a símbolo, por gradiente estocástico, para que a saída tenha o módulo esperado:

```math
w \to w + \mu\,y\,(R^2 - |y|^2)\,u^*
```

com w os coeficientes, u as amostras de entrada, y a saída e μ o passo de adaptação. No módulo constante, todos os símbolos são puxados para o mesmo raio, R² = E|a|⁴/E|a|² [22]. No dirigido por raio, cada símbolo é puxado para o raio da constelação mais próximo dele [23]. No 16QAM com potência média 1, os raios ao quadrado são 0,2, 1,0 e 1,8. O VPI usa 2, 10 e 18, que são os mesmos divididos pela potência média, 10.

Cada polarização é normalizada para potência 1, e os coeficientes começam deixando o sinal passar sem mudança. Às vezes as duas saídas convergem para a mesma polarização. Quando isso acontece, a segunda saída é refeita ortogonal à primeira, e o módulo constante roda de novo. O dirigido por raio é opcional: com pouca SNR, os raios são decididos errado, e quem refina os coeficientes é o ajuste por decisão. Os coeficientes finais são aplicados ao bloco inteiro, porque o canal é fixo na janela. O passo de adaptação vale para sinais de potência 1. O passo do VPI não é comparável, porque a normalização de lá não está no documento.

Cada atualização depende da anterior, então o laço não vira uma conta de vetores do numpy. Em Python puro, quase todo o tempo seria do interpretador, com matrizes de 2×14 a cada símbolo. O laço é compilado pelo Numba [26], que o transforma em código de máquina sem mudar o algoritmo. Com 16384 símbolos e duas polarizações, o equalizador caiu de 1,10 s para 0,016 s, e os coeficientes ficaram a 2·10⁻¹⁶ dos do laço em Python. O Numba também libera o interpretador durante o laço, e os receptores dos canais podem rodar em threads ao mesmo tempo ('pipelines/runner.py'). O código compilado fica guardado em '__pycache__', e só a primeira execução paga a compilação, de cerca de 1 s.

##### Recuperação de portadora

O desvio de frequência sai da quarta potência dos símbolos equalizados, até 1/8 da taxa de símbolos. Depois vem a busca cega de fase [25]. Para cada ângulo de teste φ_b, entre 0 e o ângulo de simetria da constelação, os símbolos são girados, levados ao ponto mais próximo, e as distâncias ao quadrado são somadas numa janela de W símbolos. Em cada símbolo, fica o ângulo de menor soma:

```math
\hat\phi_k = \arg\min_{\phi_b} \sum_{j = k - W/2}^{k + W/2} \left|y_j e^{-i\phi_b} - \hat{a}\left(y_j e^{-i\phi_b}\right)\right|^2
```

com â o ponto da constelação mais próximo. A fase é desdobrada para não pular, mas fica com um erro constante de um múltiplo do ângulo de simetria, que só os dados resolvem.

Os símbolos precisam estar na escala da constelação para que o ponto mais próximo faça sentido. A potência é ajustada para a da constelação, e depois os símbolos são divididos pelo ganho estimado contra as próprias decisões. Esse ajuste só acerta a escala se os símbolos já estiverem perto dela.

Na implementação, o ponto mais próximo é decidido eixo a eixo, nos níveis da constelação (o sinal, no BPSK e no QPSK), sem montar os símbolos girados. A soma na janela é corrida: soma o símbolo que entra e tira o que sai, em vez de uma convolução por ângulo. O laço é compilado pelo Numba, como o do equalizador. A fase escolhida é a mesma da versão anterior, com o numpy, em todos os formatos e janelas testados, e a busca ficou de 5 a 14 vezes mais rápida.

Com duas polarizações, a busca é conjunta, como no VPI. A fase dos lasers é a mesma nas duas, então uma busca em cada polarização dá a diferença constante entre elas, e uma segunda busca usa as duas juntas, com o dobro de amostras por janela. Em 2026-11-15 (16QAM, 12,9 dB de SNR, janela de 81 símbolos), a busca separada saltou de fase 15 vezes numa polarização e nenhuma na outra.

##### Ajuste dirigido por decisão

Os coeficientes do equalizador são recalculados por mínimos quadrados no bloco inteiro, usando como alvo as próprias decisões, giradas de volta para a fase recebida. Depois a portadora é recuperada de novo. É a versão em bloco do equalizador dirigido por decisão do VPI. Sem esse ajuste, o critério do módulo fica 0,7 dB abaixo do melhor equalizador possível (16QAM a 16 dB, em 2026-11-15). Com 13 dB de SNR, foram precisos 4 ajustes para as duas polarizações convergirem.

## common/

O que o transmissor e o receptor usam: filtros elétricos e mapeamento.

### filters.py

Filtros passa-baixas analógicos de Bessel, aplicados no domínio da frequência pela FFT. A banda tem a mesma definição em todo lugar (no acionamento do transmissor, na resposta do modulador e no receptor): é a frequência em que a potência cai à metade, −3 dB. O Bessel do scipy, por padrão, é normalizado pela fase. Aqui ele é normalizado pelo módulo, para que a queda de 3 dB fique na banda pedida.

Filtrar na FFT trata a janela como periódica, como acontece na fibra, e evita o transiente de partida de um filtro aplicado no tempo.

A banda equivalente de ruído é a largura de um filtro retangular ideal que deixaria passar a mesma potência de ruído branco [9, Eq. 4.4.4]:

```math
\Delta f = \int_0^\infty \frac{|H(f)|^2}{|H(0)|^2}\,df
```

Ela é calculada na grade da FFT, porque no Bessel não há fórmula fechada.

### mapping.py

Mapeamento de bits em símbolos para BPSK, QPSK, 16QAM e 64QAM. No BPSK a fase vale 0 ou π, e no QPSK o modulador em quadratura dá os quatro pontos ±1 ± i [9, seção 10.1]. Os pontos são normalizados pelo maior nível, ±1 em cada eixo, como no código do professor [15], o que deixa tudo entre −1 e 1, como a pré-distorção do modulador espera.

Todas as regras usam código de Gray, em que pontos vizinhos diferem em um bit só:

- BPSK: 0 → +1 e 1 → −1,
- QPSK: o primeiro bit escolhe o sinal da quadratura e o segundo o da fase, com a regra do BPSK em cada eixo, como no professor,
- 16QAM: os dois primeiros bits escolhem o nível em fase e os dois últimos o nível em quadratura, com 00 → −3, 01 → −1, 11 → +1 e 10 → +3 nos dois eixos, tudo dividido por 3, como no professor,
- 64QAM: a mesma regra com três bits por eixo, 000 → −7, 001 → −5, 011 → −3, 010 → −1, 110 → +1, 111 → +3, 101 → +5 e 100 → +7, tudo dividido por 7. O professor não tem o 64QAM.

As sequências do 16QAM e do 64QAM são o código de Gray refletido com 2 e 3 bits. Para achar o nível a partir dos bits de Gray, cada bit do número binário é o ou exclusivo dos bits de Gray até ele. O caminho inverso é g = i ⊕ ⌊i/2⌋.

Como os pontos formam uma grade, decidir o ponto mais próximo é decidir o nível mais próximo em cada eixo, separadamente. O 32QAM, que tem forma de cruz, ainda não entra.

## measurement/

A medida: o que precisa dos dados transmitidos. Roda nos medidores, os últimos estágios de cada canal ('components/measurement/'), e no receptor com os símbolos conhecidos.

### data_aided.py

Cadeia do DSP com os símbolos transmitidos conhecidos, usada pelo bloco 'components/rx/data_aided.py'. A medida ('coherent.py') usa daqui só o instante e o desvio de frequência, para refazer o alinhamento entre o sinal e os dados.

O instante dos símbolos e o desvio de frequência saem do produto de cada amostra pelo conjugado da amostra um símbolo antes, somado nas polarizações:

```math
D(t) = \sum_p x_p(t)\,x_p^*(t - T)
```

com T a duração de um símbolo. Esse produto não depende da rotação de polarização da fibra, cancela a fase da portadora, e transforma um desvio de frequência Δf numa rotação constante, exp(i·2πΔf·T). Ele é correlacionado com o mesmo produto feito nos símbolos transmitidos. O pico da correlação marca o instante dos símbolos, e a fase do pico é a rotação por símbolo, de onde sai o desvio. Isso vale para desvios menores que metade da taxa de símbolos, com qualquer ruído de fase dos lasers.

A fase da portadora e a polarização seguem o modelo:

```math
r_k = e^{i\phi_k} H a_k + n_k
```

com r_k o símbolo recebido, a_k o transmitido, n_k o ruído, H a matriz de polarização e φ_k a fase da portadora. H é constante na janela, porque a polarização da fibra não muda durante a simulação. A fase é a mesma nas duas polarizações, porque vem do mesmo laser e do mesmo oscilador local.

As duas são estimadas em três etapas:

1. em blocos de símbolos, uma matriz H por mínimos quadrados para cada bloco. A fase de cada bloco é o ângulo entre a matriz dele e uma referência acumulada, e a fase entre os blocos é interpolada,
2. com essa fase tirada, uma matriz H só, para a janela inteira,
3. a fase fina, símbolo a símbolo: a média móvel do produto dos símbolos corrigidos pelos transmitidos conjugados, repetida duas vezes.

Depois vem um equalizador linear de mínimos quadrados, com coeficientes espaçados de meio símbolo, que usa as duas polarizações para formar cada saída. Ele corrige o que sobra de filtragem e de PMD. A fase fina é refeita depois dele, e um ganho por polarização tira o viés do equalizador. Nada aqui corrige o desbalanço entre os braços I e Q do transmissor: o equalizador é linear, como o do VPI, e a imagem do sinal que esse desbalanço cria fica como ruído.

### q_factor.py

Fator Q e BER com ruído gaussiano. No OOK, os bits 1 e 0 chegam em dois níveis de corrente, I_1 e I_0, com desvios σ_1 e σ_0 por causa do ruído. Com ruído gaussiano [9, Eq. 4.6.6–4.6.11]:

```math
I_D = \frac{\sigma_0 I_1 + \sigma_1 I_0}{\sigma_0 + \sigma_1}, \qquad
Q = \frac{I_1 - I_0}{\sigma_1 + \sigma_0}, \qquad
\mathrm{BER} = \frac{1}{2}\mathrm{erfc}\left(\frac{Q}{\sqrt{2}}\right)
```

I_D é o limiar de decisão. Ele fica à mesma distância dos dois níveis quando medida em desvios, (I_1 − I_D)/σ_1 = (I_D − I_0)/σ_0 = Q, o que iguala a chance de errar um 1 e um 0. O mínimo exato da BER tem um termo a mais, com o logaritmo da razão entre os desvios, que o Agrawal despreza.

O fator Q é usado no lugar da contagem de erros porque as BER de interesse no IMDD (de 1e-9 a 1e-12) exigiriam contar 1e10 bits ou mais, e Q se estima com algumas centenas. Com interferência entre símbolos (dispersão, chirp), as distribuições deixam de ser gaussianas, e Q passa a medir a abertura do olho: a BER calculada vira uma estimativa.

### imdd.py

Medida do receptor IMDD, com o fator Q de 'q_factor.py'.

O instante de decisão é procurado em até dois símbolos depois do início de cada símbolo, com os bits transmitidos conhecidos, e fica o de maior Q. Isso cobre o atraso dos filtros e da resposta do laser. Os símbolos das bordas da janela ficam fora da medida.

No PAM de M níveis, cada olho, entre dois níveis vizinhos, é tratado como o olho do OOK, com o seu limiar e o seu Q. O instante de decisão vem da correlação do sinal com a sequência de níveis transmitida, procurada na janela inteira, o que cobre o atraso de um canal WDM fora do centro da banda. Depois ele é refinado, em até um símbolo, pelo Q do pior olho. Cada olho contribui para os erros dos seus dois níveis, e com Gray um erro para o nível vizinho troca um bit só:

```math
\mathrm{SER} = \frac{1}{M}\sum_{i=1}^{M-1}\mathrm{erfc}\left(\frac{Q_i}{\sqrt{2}}\right), \qquad
\mathrm{BER} = \frac{\mathrm{SER}}{\log_2 M}
```

com SER a taxa de erro de símbolo e Q_i o fator Q do olho i. Com M = 2, volta a fórmula do OOK. A generalização para M níveis não está no Agrawal.

### coherent.py

Medida do receptor coerente. Há três caminhos:

- sem DSP: uma polarização, só o instante dos símbolos e um ganho complexo,
- com o DSP de símbolos conhecidos: os símbolos já chegam equalizados, e a medida refaz o instante no sinal da entrada do DSP ('data_aided.py'),
- com o DSP cego: os símbolos já chegam prontos, e a medida só os casa com os dados (qual polarização é qual, atraso e giro), como o bloco de sincronização do VPI [16], e conta os saltos de fase.

O simulador conhece os símbolos transmitidos, então o instante dos símbolos sai da correlação entre o sinal recebido e os símbolos transmitidos, procurada na janela inteira. O professor correlaciona com uma sequência de sincronismo no início do quadro [15].

Sem DSP, um ganho complexo g, calculado por mínimos quadrados entre os símbolos recebidos r e os transmitidos a, tira a escala da corrente e um giro constante da constelação:

```math
g = \frac{\sum r\,a^*}{\sum |a|^2}
```

Ele não corrige uma fase que varia no tempo: sem recuperação de portadora, um desvio de frequência ou o ruído de fase do oscilador local aparecem como erro.

A EVM (magnitude do vetor de erro) mede a distância média entre os símbolos recebidos e os transmitidos, relativa à potência da constelação. Com ruído aditivo, SNR = 1/EVM²:

```math
\mathrm{EVM} = \sqrt{\frac{\sum |r/g - a|^2}{\sum |a|^2}}
```

No BPSK e no QPSK, cada bit é uma decisão entre dois níveis simétricos, numa quadratura, com limiar zero. Juntando todas essas decisões, Q e a BER saem como no OOK [9, Eq. 10.3.2 e 10.3.7]. No QAM quadrado, os bits não são decisões entre dois níveis, e a BER estimada é a que a SNR medida daria com ruído gaussiano e Gray, contando só os erros para o vizinho mais próximo [17]:

```math
\mathrm{BER} = \frac{4}{k}\left(1 - \frac{1}{\sqrt{M}}\right)\frac{1}{2}\mathrm{erfc}\sqrt{\frac{3\,\mathrm{SNR}}{2(M - 1)}}, \qquad k = \log_2 M
```

com M o número de pontos e k os bits por símbolo. No 16QAM, ela é (3/8)·erfc(√(SNR/10)), a mesma do ajuste em 'memory/reference/vpi/ajuste_abc.py'. O Q informado é o que daria essa BER pela fórmula do OOK. MI e GMI ficam fora dessa medida, em 'information.py'.

#### Casamento da saída cega com os dados

O receptor cego não sabe qual saída é qual polarização, nem o atraso em símbolos, nem o giro da constelação. Para cada par (saída, polarização transmitida) e cada atraso de até 16 símbolos, a medida soma o módulo ao quadrado da correlação em blocos de 128 símbolos. Essa soma não depende do giro de cada bloco, então funciona mesmo com saltos de fase no meio. Fica o par e o atraso de maior soma.

Depois, em cada bloco, é calculado o giro que alinha a saída aos dados. O giro mais frequente é tirado da sequência inteira, e cada mudança de giro entre blocos vizinhos conta como um salto de fase.

### information.py

A informação mútua (MI) e a informação mútua generalizada (GMI) medem quantos bits por símbolo um código corretor de erros conseguiria recuperar do sinal. Elas não estão no Agrawal [19].

Com símbolos equiprováveis de uma constelação de M = 2^k pontos c_j, e um decodificador que supõe ruído gaussiano de variância σ², para N símbolos recebidos y_n com x_n transmitido:

```math
\mathrm{MI} = k - \frac{1}{N}\sum_n \log_2 \sum_j \exp\left(-\frac{|y_n - c_j|^2 - |y_n - x_n|^2}{\sigma^2}\right)
```

```math
\mathrm{GMI} = k - \frac{1}{N}\sum_n \sum_i \log_2\left[1 + e^{-(1 - 2b_{ni})L_{ni}}\right], \qquad
L_{ni} = \ln\sum_{j:\,b_i(c_j) = 0} e^{-|y_n - c_j|^2/\sigma^2} - \ln\sum_{j:\,b_i(c_j) = 1} e^{-|y_n - c_j|^2/\sigma^2}
```

com b_ni o bit i transmitido no símbolo n e L_ni a razão de verossimilhança desse bit: positiva quando o símbolo recebido indica 0, negativa quando indica 1. Se σ² não for dado, ele é medido como a média de |y − x|². As somas de exponenciais são feitas em escala logarítmica e em blocos de símbolos, para não estourar os números nem a memória.

A MI é a taxa possível decodificando símbolo a símbolo, e a GMI decodificando bit a bit, que é o que os códigos usados em sistemas ópticos fazem. Sempre GMI ≤ MI ≤ k. No BPSK e no QPSK, em que cada bit é uma decisão independente, as duas são iguais. A GMI depende de como os bits são atribuídos aos pontos, que aqui é o Gray de 'mapping.py'.

A conta é feita por polarização, com os símbolos já alinhados aos transmitidos, num medidor próprio, o estágio 'chN.information' (bloco `InformationMeter`). A chave `mutual_information` da simulação liga ou desliga esse estágio. Sem DSP, os símbolos são amostrados e normalizados como na medida sem DSP de 'coherent.py' (`normalized_symbols`).

O ruído real não é gaussiano (desbalanço IQ, vazamento de portadora, não linearidade da fibra). Então os valores são os que um decodificador que supõe ruído gaussiano alcançaria com esse sinal, e não a capacidade do canal.

## Referências

[1] P. R. Banner, S. L. Rolston, J. W. Britton, "BIFROST: A First-Principles Model of Polarization Mode Dispersion in Optical Fiber", Phys. Rev. Applied 25(3), 034054 (2026), arXiv:2510.01212, seção IV.5, Eq. (18).

[2] M. E. Muller, "A note on a method for generating points uniformly on n-dimensional spheres", Commun. ACM 2(4), 19–20 (1959).

[3] F. Mezzadri, "How to generate random matrices from the classical compact groups", Notices AMS 54(5), 592–604 (2007).

[4] C. D. Poole, R. E. Wagner, "Phenomenological approach to polarisation dispersion in long single-mode fibres", Electron. Lett. 22(19), 1029–1030 (1986).

[5] J. P. Gordon, H. Kogelnik, "PMD fundamentals: Polarization mode dispersion in optical fibers", PNAS 97(9), 4541–4550 (2000).

[6] G. P. Agrawal, Nonlinear Fiber Optics. Seção 1.2.3 (expansão de β(ω)), 2.3 (equação de propagação), 2.4.1 (split-step) e capítulo 4 (SPM e comprimento efetivo). Conferir os números na edição usada.

[7] D. Marcuse, C. R. Menyuk, P. K. A. Wai, "Application of the Manakov-PMD equation to studies of signal propagation in optical fibers with randomly varying birefringence", J. Lightwave Technol. 15(9), 1735–1746 (1997).

[8] O. V. Sinkin, R. Holzlöhner, J. Zweck, C. R. Menyuk, "Optimization of the split-step Fourier method in modeling optical-fiber communications systems", J. Lightwave Technol. 21(1), 61–68 (2003).

[9] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica (tradução de Fiber-Optic Communication Systems). Numeração de seções e equações do exemplar usado no projeto; conferir a edição. No laser, seção 3.3: Eq. 3.3.1–3.3.3 (equações de taxa em número), 3.3.8 (potência por faceta), 3.3.15 (compressão de ganho), 3.3.16 (fase), 3.3.17–3.3.23 (pequeno sinal e banda de 3 dB), 3.3.25–3.3.28 (forças de Langevin), 3.3.33–3.3.37 (ruído de fase e largura de linha). Nos outros arquivos, a equação vem citada no texto.

[10] Notebook do professor, '2_Laser_sources': formulação em densidade.

[11] C. H. Henry, "Theory of the linewidth of semiconductor lasers", IEEE J. Quantum Electron. 18(2), 259–264 (1982).

[12] R. P. Brent, Algorithms for Minimization without Derivatives, Prentice-Hall (1973), capítulo 4.

[13] P. E. Kloeden, E. Platen, Numerical Solution of Stochastic Differential Equations, Springer (1992). Método de Euler–Maruyama.

[14] L. A. Coldren, S. W. Corzine, M. L. Mašanović, Diode Lasers and Photonic Integrated Circuits, 2ª ed., Wiley (2012), capítulo 5. Resposta de pequeno sinal com compressão de ganho.

[15] Código do professor ('draft.py') e notebook '4_EDFAsAndReceivers': amplificador, híbrida, formatação de pulso, filtro óptico, mapeamento e receptor QAM.

[16] Documento de parâmetros da simulação WDM 400G ZR do VPI ('memory/reference/vpi/Documentacao_Parametros_Simulacao_WDM_400G_ZR (1).md'), seções 2 (transmissor), 7 (receptor), 8 (DSP) e 9 (sincronização).

[17] J. G. Proakis, M. Salehi, Digital Communications, 5ª ed., McGraw-Hill (2008). Capítulo 4 (probabilidade de erro do QAM) e capítulo 9 (critério de Nyquist e cosseno levantado). Conferir as seções na edição usada.

[18] A. V. Oppenheim, R. W. Schafer, Discrete-Time Signal Processing, 3ª ed., Pearson (2010), seção 4.8.3. Ruído de quantização e SQNR.

[19] A. Alvarado, E. Agrell, D. Lavery, R. Maher, P. Bayvel, "Replacing the soft-decision FEC limit paradigm in the design of optical communication systems", J. Lightwave Technol. 33(20), 4338–4352 (2015).

[20] S. J. Savory, "Digital coherent optical receivers: algorithms and subsystems", IEEE J. Sel. Top. Quantum Electron. 16(5), 1164–1179 (2010).

[21] A. Leven, N. Kaneda, U.-V. Koc, Y.-K. Chen, "Frequency estimation in intradyne reception", IEEE Photon. Technol. Lett. 19(6), 366–368 (2007).

[22] D. N. Godard, "Self-recovering equalization and carrier tracking in two-dimensional data communication systems", IEEE Trans. Commun. 28(11), 1867–1875 (1980).

[23] I. Fatadin, D. Ives, S. J. Savory, "Blind equalization and carrier phase recovery in a 16-QAM optical coherent system", J. Lightwave Technol. 27(15), 3042–3049 (2009).

[24] B. Szafraniec, B. Nebendahl, T. Marshall, "Polarization demultiplexing in Stokes space", Opt. Express 18(17), 17928–17939 (2010).

[25] T. Pfau, S. Hoffmann, R. Noé, "Hardware-efficient coherent digital receiver concept with feedforward carrier recovery for M-QAM constellations", J. Lightwave Technol. 27(8), 989–999 (2009).

[26] S. K. Lam, A. Pitrou, S. Seibert, "Numba: a LLVM-based Python JIT compiler", Proc. Second Workshop on the LLVM Compiler Infrastructure in HPC (2015).

[27] Intel, "Intel oneAPI Math Kernel Library (oneMKL) Developer Reference: Fourier Transform Functions". https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/current/fourier-transform-functions.html
