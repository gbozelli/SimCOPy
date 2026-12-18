# Components - RX

Blocos do receptor, na ordem do sinal. O IMDD tem só o fotodiodo, e a decisão é feita nos componentes de medição. O coerente possui mais componentes: o oscilador local, híbrida com detecção balanceada, compensação da dispersão, filtro casado, o conversor analógico-digital, o receptor (cego ou com os símbolos conhecidos) e o demapeador, que fecha o receptor.

## photodiode.py

Fotodetector p-i-n do IMDD [2, seção 5]. A corrente é a responsividade vezes a potência, somada nas duas polarizações, mais a corrente de escuro. Os ruídos de disparo e térmico são somados antes do filtro [1, seção 4.4]:

```math
\sigma_s^2 = 2q\,(I + I_d)\,\Delta f, \qquad \sigma_T^2 = i_T^2\,\Delta f
```

com Δf a banda de ruído do filtro e i_T a densidade do ruído térmico, em A/√Hz. O filtro é um passa-baixas com banda numa fração da taxa de símbolos, como no VPI (1,15 vezes, Bessel) [3]. A saída é uma corrente real numa linha só, guardada como complexa com a parte imaginária nula [3], como no detector do notebook 07. O ruído vem do gerador do próprio bloco.

## coherent.py

### Oscilador local travado

Cópia do laser do transmissor, escalada para a potência pedida. É o homódino ideal [1, seção 4.5.2, 4]: o ruído de fase do laser e o do oscilador são o mesmo, então se cancelam no batimento. Um desvio de frequência opcional gira a cópia, sem acrescentar ruído. O oscilador livre não é um bloco daqui: é um laser de onda contínua ('tx/laser.py') com o seu próprio ruído, sintonizado na frequência do canal.

### Receptor coerente

Híbrida de 90° e detecção balanceada, como no receptor do código do professor [5]. A híbrida soma o sinal e o oscilador local em quatro saídas, com o oscilador em 0°, 180°, 90° e 270°. Cada saída vai para um fotodiodo, cada um com o seu próprio ruído, e os pares são subtraídos: a primeira diferença dá I e a segunda dá Q. A potência do sinal, a do oscilador e a corrente de escuro aparecem igualmente nos dois fotodiodos de cada par e se cancelam, e sobra o batimento. Depois vem o mesmo filtro do fotodiodo. Sem ruído:

```math
I + iQ = R\,A_s\,A_{LO}^{*}
```

com R a responsividade, A_s o sinal e A_LO o oscilador local.
Com uma polarização, só a X do sinal é misturada. Com duas, é o receptor com diversidade de polarização [1, seção 8.7.3, Fig. 8.39]: o oscilador é dividido meio a meio entre duas híbridas, uma para X e outra para Y, como no código do professor [5], e a saída tem uma linha por polarização, na base do receptor. Desfazer a rotação da polarização no enlace é trabalho do DSP.

## dsp.py

Blocos do DSP que rodam na grade da simulação, sem os símbolos transmitidos. A parte que usa os dados (atraso, fase, polarização) é o receptor com os símbolos conhecidos ('data_aided.py'), e nesse modo não há conversor analógico-digital [4, dúvida 40].

### Compensação de dispersão

Desfaz a dispersão acumulada do enlace com os valores verdadeiros das fibras, não estimados [6, D-7], por um filtro de fase na FFT [1, seção 8.7.3]. A inclinação da dispersão também entra. O canal fica na posição dele dentro da envoltória até o oscilador local trazê-lo para 0 Hz, então o filtro é deslocado pela frequência do oscilador em relação ao centro. Sem esse deslocamento, a dispersão de um canal fora do centro viraria um atraso de grupo a mais.

### Desvio de frequência

Estima o desvio entre o sinal e o oscilador pela quarta potência: elevar um sinal QPSK à quarta apaga a modulação e deixa uma raia em quatro vezes o desvio [7]. A raia é procurada até um dezesseis avos da taxa de símbolos e refinada por uma parábola entre as raias vizinhas. Mesmo num sinal sem ruído, os dados espalham a raia e o refinamento erra da ordem de 10⁻⁵ da taxa de símbolos, o que a recuperação de fase absorve. O bloco é opcional e frágil no 16QAM, em que a quarta potência não apaga toda a modulação.

### Filtro casado

Raiz do cosseno levantado, o par do pulso do transmissor quando ele é a raiz ('tx/iq_driver.py'). O produto das duas raízes é o cosseno levantado, que fecha o critério de Nyquist, e o sinal volta a valer o símbolo no centro de cada intervalo.

## adc.py

Os dois blocos rodam na taxa do DSP, num sinal separado da grade da simulação, e não usam os dados nem sorteiam nada [4, seção 12].

### Conversor analógico-digital

Pega uma amostra a cada tantas da grade, até chegar às amostras por símbolo do conversor, a partir de um deslocamento escolhido. Quando a grade não tem um múltiplo das amostras do conversor (15 amostras por símbolo para um conversor de 2, por exemplo), o sinal é deslocado e reamostrado pela FFT, em vez de decimado ('kernels/README.md', seção adc.py). Com um múltiplo, a decimação continua a mesma. Não há recuperação de relógio, porque o equalizador fracionário absorve a fase de amostragem. A parte real e a imaginária são quantizadas em separado, em níveis uniformes, com o fundo de escala num múltiplo do valor eficaz de cada uma, e o que passa do fundo de escala é ceifado. Sem bits, o conversor só amostra.

### Receptor cego

A cadeia de DSP do VPI sem os dados transmitidos [4, seção 12.1, 9]:
- separação das polarizações pelos parâmetros de Stokes,
- equalizador adaptativo a duas amostras por símbolo (CMA e, opcionalmente, RDE),
- recuperação do desvio de frequência e da fase pela busca cega de fase,
- iterações dirigidas por decisão.

O detalhe de cada passo está em 'kernels/README.md', seção dsp [8]. A saída tem um símbolo por amostra, mas ainda não é casada com os dados: a troca de polarizações, o atraso e a ambiguidade de rotação de 90° são resolvidos na medida ('measurement/aligner.py'), como faz o VPI. O desvio de frequência estimado pode ser pedido ao bloco, mas a estimativa refaz a cadeia inteira.

## data_aided.py

O receptor com os símbolos transmitidos conhecidos: instante, desvio de frequência, fase da portadora, polarização e equalizador, com os símbolos que saem do mapeador como referência (detalhes em 'kernels/README.md', seção measurement/data_aided.py [8]). Assim a medida vê a física do enlace, sem a convergência de um algoritmo cego no meio. A saída são os símbolos medidos, sem as guardas das bordas, já alinhados aos transmitidos. É o único bloco do receptor que importa de 'kernels/measurement', com uma exceção no import-linter.

## demapper.py

Símbolos para bits, pela decisão do ponto mais próximo da constelação. Fecha o receptor coerente, depois do receptor com os símbolos conhecidos ou do casamento do receptor cego. O IMDD não tem demapeador, porque o limiar de decisão sai da medida.

## Referências

[1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica (tradução de Fiber-Optic Communication Systems). Seção 4.4 (ruído do fotodetector), seção 4.5.2 (detecção homódina) e seção 8.7.3 com a Fig. 8.39 (receptor com diversidade de polarização e compensação eletrônica da dispersão). Numeração do exemplar usado no projeto; conferir a edição.

[2] 'memory/docs/fotodetectores.md': física, código do professor, configuração e bloco do fotodetector.

[3] 'memory/docs/arquitetura.md': C-21 e C-22 (filtro Bessel com banda derivada da taxa de símbolos) e 'memory/docs/decisoes.md', D-5 (sinal elétrico real guardado como complexo).

[4] 'memory/docs/duvidas_abertas.md', dúvidas 40 (amostras por símbolo do conversor) e 54 (modelo do receptor coerente), e 'memory/docs/sistema_coerente.md', seções 3, 11.2, 12.1 e 12.2.

[5] Código do professor ('draft.py'): receptor coerente com quatro fotodiodos e divisão do oscilador local entre as polarizações.

[6] 'memory/docs/decisoes.md', D-7: o receptor recebe o comprimento e a dispersão verdadeiros do enlace.

[7] S. J. Savory, "Digital coherent optical receivers: algorithms and subsystems", IEEE J. Sel. Top. Quantum Electron. 16(5), 1164–1179 (2010), e A. Leven, N. Kaneda, U.-V. Koc, Y.-K. Chen, "Frequency estimation in intradyne reception", IEEE Photon. Technol. Lett. 19(6), 366–368 (2007).

[8] 'kernels/README.md': híbrida, ruído do receptor, filtros, quantização e DSP, com as referências de cada um.

[9] Documento de parâmetros da simulação WDM 400G ZR do VPI ('memory/reference/vpi/Documentacao_Parametros_Simulacao_WDM_400G_ZR (1).md'): receptor e DSP.
