# Components - Optical

Os componentes aqui são montados como classes inteiras, possuindo tanto as configurações declaradas do componente quanto funções para calcular configurações derivadas. As funções aqui não realizam nenhum tipo de cálculo de transformação do sinal, somente derivação de parâmetros.
Funções de transformação do sinal ocorrem na pasta 'kernels', e possuem a mesma organização daqui.

## amplifier.py

EDFA. Há dois modos:
- ganho fixo,
- potência de saída controlada: ganho considera todos a potência somada de todos os canais (número de canais x potência de saída por canal) [3].
No modo controlado:

```math
G = \frac{N_{canais}\,P_{out}}{P_{in}}
```

com P_in sendo a potência na banda ocupada pelos canais (em frequência óptica relativa). A ASE acumulada fora dessa banda depende da taxa de amostragem da grade, e por isso não entra na conta do ganho, somente a ASE que cai dentro da banda é calculada. Sem a banda do sinal, a potência de entrada é a potência total. Um alvo abaixo da potência de entrada daria G < 1 e é recusado.
Na saturação, o coeficiente de ganho satura como g = g_0/(1 + P/P_s) [1, Exercício 7.2]. Integrando dP/dz = g_0·P/(1 + P/P_s) no comprimento do amplificador:

```math
\ln G + (G - 1)\frac{P_{in}}{P_s} = \ln G_0
```

com G_0 o ganho de pequeno sinal, dado na configuração, e P_in a potência média de entrada. A equação é resolvida pelo método de Brent entre 1 e G_0 [2]. O EDFA responde à potência média, não a pulsos isolados [1, seção 7.2.2]. A saturação só vale no ganho fixo, no modo controlado, o ganho é o que o controle impõe.
O ruído segue as decisões do amplificador [3], com as equações em 'kernels/README.md' [7]:
- n_sp sai da figura de ruído pela Eq. 7.2.15 invertida, no ganho que o amplificador de fato aplica,
- S_ASE em cada polarização, com hν na frequência central da banda,
- um campo (1, N) sai (2, N), porque a ASE é despolarizada,
- a ASE ocupa a banda inteira da grade.
Com G = 1 não há ASE. O ruído vem de um gerador aleatório próprio de cada amplificador, sendo o mesmo para a mesma semente e o mesmo bloco, mas muda de um amplificador para outro entre spans e entre canais.

## fiber.py

A configuração e a frequência central vêm já declarados. O bloco calcula β2, γ, α e β3 com a mesma função que a validação usa. Depois essa configuração e esses parâmetros derivados são juntados para que o SSFM seja calculado. 
A PMD da configuração é passada para o kernel, mas se a birrefringência é desligada, o coeficiente da PMD vai como zero.
Sem PMD, o kernel não gira a polarização. Um campo de somente uma polarização passa sem PMD, mas emite um aviso. Nas montagens isso não acontece, porque os lasers já emitem duas polarizações.
Com PMD, o passo do SSFM é limitado a um décimo do comprimento da fibra [4]. Um passo maior que comprimento de correlação recebe uma rotação só, então o número de seções independentes é o número de passos, e com poucos passos o DGD total não tem amostras suficientes para satisfazer distribuição maxwelliana.
O tempo é o do referencial que anda com o pulso, e a saída não é atrasada por L/v_g. A saída tem a mesma grade, geometria, canal e `reference_offset` da entrada.
O bloco também devolve o sinal em várias posições pedidas numa propagação só, com os passos ajustados para cair nas posições [4]. Serve para ver a evolução ao longo da fibra sem propagar de novo a cada posição.

## polarization.py

Divisor (PBS) e combinador (PBC) de feixe por polarização, os dois só no canal coerente de dupla polarização. O combinador fica no transmissor, logo depois dos dois moduladores IQ, e junta as duas portas no campo em X e Y. O divisor fica no receptor, depois do demultiplexador e antes da híbrida, e separa o campo nas duas portas. Os dois recebem e devolvem um campo (2, N).
O padrão é ideal: eixos alinhados com X e Y, sem perda e sem diafonia, e aí os blocos não mudam o sinal. Três parâmetros tiram o componente do ideal:
- o ângulo dos eixos do componente em relação a X e Y,
- a razão de extinção, que deixa vazar para uma porta uma parte do campo da outra,
- a perda de inserção, igual nas duas portas.

Um ângulo qualquer no divisor é só uma rotação a mais, que o equalizador adaptativo desfaz como desfaz a da fibra. A razão de extinção finita, ao contrário, mistura as portas de um jeito que não é uma rotação, e o DSP não recupera tudo.

## power.py

Controle da potência de lançamento, no fim do transmissor de cada canal. O campo é multiplicado por √(P/P_in), um fator real, então a forma de onda e a divisão de potência entre as polarizações não mudam. A potência é a média, somando as polarizações. Uma entrada de potência nula é recusada.

## wdm.py

A frequência de operação de cada canal vem da configuração do sistema: é a frequência central (193,7 THz, por padrão) mais o desvio do canal, que é a posição dele no pente de canais, em múltiplos do espaçamento e simétrica em torno do centro. Com três canais espaçados de 75 GHz, os desvios são −75, 0 e +75 GHz, e os canais operam em 193,625, 193,7 e 193,775 THz. O laser de cada canal recebe essa frequência absoluta, e a fibra e o amplificador recebem a central (para β2, γ e a energia do fóton da ASE).
O simulador não amostra a luz a 193 THz, só a envoltória: a variação lenta em torno de uma frequência de referência (ver 'kernels/README.md', seção Convenções) [7]. O `reference_offset` de um sinal diz onde está essa referência, como distância até a frequência central. Ele nunca é a frequência absoluta, que é sempre a central mais o `reference_offset`. Ao longo do caminho [8]:
- no transmissor, cada canal é gerado com a referência na sua própria frequência, então a envoltória fica centrada em 0 Hz, e o `reference_offset` é o desvio do canal,
- o multiplexador confere que cada canal chegou com o `reference_offset` esperado, desloca cada envoltória pelo seu desvio e soma. Agora todos têm a mesma referência, a frequência central, e o `reference_offset` do sinal somado é 0. O canal de +75 GHz aparece em +75 GHz dentro da envoltória,
- o demultiplexador filtra um canal sem trocar a referência, então o canal continua em +75 GHz e o `reference_offset` continua 0. Quem traz o canal para 0 Hz é o oscilador local do receptor coerente, sintonizado na frequência do canal. No IMDD não é preciso, porque o fotodetector mede a potência, que não depende da posição do canal.

Em nenhum passo a luz muda de frequência. Só muda a referência a partir da qual a envoltória é medida.

### Multiplexador

Sem filtro, é uma soma ideal, como no código do professor [6]. Com o filtro óptico ligado, cada canal passa por ele, centrado na frequência do filtro, antes da soma, e a perda de inserção do multiplexador atenua o campo agregado, como no multiplexador do VPI [5]. Um canal (1, N) entra com Y = 0, e a saída é sempre (2, N).
O campo agregado não tem uma geometria própria, porque são vários canais, que podem ter parâmetros diferentes, como a taxa de símbolos. A saída usa a taxa do primeiro canal para preencher esse campo do sinal, mas nada entre o mux e o demux a usa, e o demux põe de volta a do canal certo.

### Demultiplexador

Filtro óptico passa-banda centrado no canal ('kernels/link/wdm.py'), aplicado na FFT em cada polarização. A saída volta a ter a identificação do canal e a geometria dele. Cada canal tem o seu demux e o seu receptor nas montagens ('pipelines/'), então todos os canais são medidos.
O que passa pelo filtro é a diafonia linear dos outros canais [1, Eq. 6.3.1]:

```math
P = P_m + \sum_{n \ne m} |H(f_n - f_m)|^2 P_n
```

Os canais ficam simétricos em torno do centro, então o canal do meio recebe vazamento dos dois lados, e os das pontas só de um. Com um filtro gaussiano de banda igual ao espaçamento, o do meio recebe o dobro.

## Referências

[1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica (tradução de Fiber-Optic Communication Systems). Seção 7.2.2 e Exercício 7.2 (saturação do ganho), Eq. 7.2.15 (figura de ruído) e Eq. 6.3.1 (diafonia linear). Numeração do exemplar usado no projeto; conferir a edição.

[2] R. P. Brent, Algorithms for Minimization without Derivatives, Prentice-Hall (1973), capítulo 4.

[3] 'memory/docs/amplificadores.md', seção 8: decisões do amplificador (potência por canal, ganho pela potência de entrada, ASE nas duas polarizações e na banda inteira, energia do fóton na frequência central). A banda da ASE e a potência de entrada medida só na banda dos canais estão na dúvida 24 de 'memory/docs/duvidas_abertas.md'.

[4] 'memory/docs/duvidas_abertas.md', dúvidas 32 (sinal ao longo da fibra), 33 (campo de uma polarização com PMD) e 34 (número mínimo de passos com PMD), e notebook 01, seção 4.1.

[5] Documento de parâmetros da simulação WDM 400G ZR do VPI ('memory/reference/vpi/Documentacao_Parametros_Simulacao_WDM_400G_ZR (1).md'), seção 3 (multiplexador).

[6] Código do professor ('draft.py'): amplificador, soma dos canais no multiplexador e filtro óptico retangular.

[7] 'kernels/README.md': convenção da envoltória, equações do SSFM, da PMD, do ruído do amplificador e dos filtros ópticos, com as referências de cada uma.

[8] 'memory/docs/mux_demux.md', seção 6: decisões de 2026-11-12 sobre quem desloca os canais (X1), a soma ideal ou com filtro (X3) e onde o canal fica depois do demultiplexador (X5).
