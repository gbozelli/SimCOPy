# Components - TX

Blocos do transmissor, na ordem do sinal. O IMDD vai da fonte de bits ao mapeador, ao acionamento IMDD e daí ao laser de modulação direta ou ao modulador externo. O coerente vai da fonte de bits ao mapeador, ao acionamento IQ, ao laser de onda contínua e ao modulador IQ. Nos dois, o controle da potência de lançamento ('optical/power.py') fecha o transmissor.

## bits_source.py

Bits equiprováveis, sorteados só pela semente do canal, como a semente de cada canal no VPI [5, 7]. A semente geral da simulação não muda os bits, só os ruídos, então duas simulações com ruídos diferentes transmitem os mesmos dados. Com duas polarizações, os bits são divididos meio a meio, uma linha por polarização. A entrada do bloco é ignorada, porque a fonte é o começo da cadeia.

## mapper.py

Bits para símbolos, um sinal digital com uma amostra por símbolo. No IMDD, os símbolos são os níveis entre 0 e 1: no OOK cada bit é um nível (0 ou 1), e no PAM4 cada par de bits escolhe um de quatro níveis igualmente espaçados, pelo código de Gray (00, 01, 11, 10, do mais baixo ao mais alto), então níveis vizinhos diferem em um bit só. No coerente, são os pontos da constelação ('kernels/common/mapping.py'). Os símbolos ficam guardados no resultado, e o receptor com os símbolos conhecidos e o casamento do receptor cego os usam como referência, sem mapear os bits de novo.

## imdd_driver.py

Sinal elétrico do IMDD, com valores entre 0 e 1, a partir dos níveis do mapeador. Cada nível é repetido pelo número de amostras por símbolo, formando o NRZ, e se a janela tem amostras sobrando, o último nível é mantido até o fim.
Com o filtro elétrico ligado, o NRZ passa por um passa-baixas com −3 dB em uma fração da taxa de símbolos. Sem o filtro, sai o NRZ ideal, como no notebook 07 [5]. Só aceita uma polarização.

## iq_driver.py

Sinal elétrico do coerente, I + iQ, uma linha por polarização. Cada símbolo do mapeador vira um pulso de Nyquist [6, 9]:
- cosseno levantado, como o conversor digital-analógico do código do professor [8], com o sinal valendo o símbolo no centro de cada intervalo,
- raiz do cosseno levantado, como no VPI [7], que só fecha o critério de Nyquist depois do filtro casado no receptor.

O pulso é aplicado na FFT, então o filtro é periódico na janela, e a janela precisa conter um número inteiro de símbolos. O formato pedido tem que bater com os bits por símbolo do sinal.

## laser.py

Dois modelos de laser [2]:
- o laser de onda contínua (modelo B da aula): potência constante e ruído de fase de largura de linha finita, usado como portadora do modulador externo e do modulador IQ,
- o laser de modulação direta (modelo A): a corrente segue o sinal elétrico e o campo sai das equações de taxa.

A corrente do laser de modulação direta é proporcional à corrente de limiar [1, Eq. 3.3.14]:

```math
I(t) = I_{th}\,\left(b + m\,x(t)\right)
```

com b a razão de polarização, m a razão de modulação e x o sinal elétrico entre 0 e 1. A integração começa no estado estacionário da corrente inicial, então não há transitório de ligação. Com ruído, entram as forças de Langevin e a fase inicial é sorteada uniformemente. A potência é a de uma face [1, Eq. 3.3.8].
A fase das equações de taxa gira mesmo sem modulação, porque a frequência do laser depende da densidade de portadores. O bloco tira essa rotação, medida no estado estacionário da corrente de polarização, então a envoltória fica centrada na frequência do laser polarizado e o que sobra é o chirp. O sinal da fase segue o Agrawal: a frequência instantânea é (1/2π)·dφ/dt, positiva para o azul [1, Eq. 3.4.1], e com a portadora da convenção do projeto a envoltória gira como exp(−iφ).
Os dois lasers saem com o campo inteiro na polarização X e a Y vazia [2]. O ruído de cada laser vem do gerador do canal, com um papel próprio (laser do transmissor, oscilador local, ruído do laser direto), então o laser do transmissor e o oscilador local livre do mesmo canal têm ruídos independentes.
O laser recebe a frequência absoluta do canal (a central mais o desvio do canal), usada para a energia do fóton e os parâmetros derivados. O sinal de saída leva o desvio do canal como a sua referência, como descrito em 'optical/README.md', seção wdm.py [4]. O laser de onda contínua aceita ainda um desvio próprio de frequência, em relação ao canal, que aparece como uma rotação da envoltória.

## modulator.py

Modulador externo do IMDD: um laser de onda contínua seguido de um MZM em push-pull. A tensão do sinal é

```math
v(t) = A\,V_\pi\,\left(2x(t) - 1\right)
```

com A a amplitude de acionamento (pico por braço sobre V_π), aplicada com sinais opostos nos dois braços em torno da polarização. Com a polarização em V_π/2 e A = 0,25, a transmissão em potência vai de 0 (x = 0) a 1 (x = 1), como no notebook 07 [5]. A banda do modulador (S21) é um Bessel aplicado à tensão [3, M5].
A extinção finita vem do desbalanço das amplitudes dos braços, como no código do professor [3, M4, 8]:

```math
a_1 + a_2 = 10^{-IL/20}, \qquad \frac{a_1 - a_2}{a_1 + a_2} = 10^{-ER/20}
```

com IL a perda de inserção e ER a razão de extinção, em dB. Sem perda e com extinção infinita, os dois braços valem 1/2. A potência de saída não é corrigida aqui, quem a fixa é o controle de potência [3, M9].

## iq_modulator.py

Modulador IQ do coerente: dois MZMs em paralelo, um para I e um para Q, com uma defasagem de 90° entre eles [1, seção 10.1.2, Fig. 10.3]. Cada MZM fica no nulo, com polarização em V_π, e trabalha em torno de zero, então o campo sai com sinal positivo ou negativo. O bloco não lê a polarização da configuração, porque uma regra da configuração garante que ela é V_π no coerente [4, dúvida 10]. O campo é

```math
E = \frac{E_{in}}{2}\left[t_I + g_Q\,e^{i\theta}\,t_Q\right], \qquad \theta = \frac{\pi}{2} + \Delta\theta
```

com t_I e t_Q as transmissões dos dois MZMs, g_Q o desbalanço de ganho de Q e Δθ o desbalanço de fase. Imperfeições, todas decididas em 'memory/docs/moduladores.md' [3]:
- extinção finita pelo desbalanço dos braços, como no modulador externo (M4),
- banda do modulador (S21) como um Bessel aplicado às tensões (M5),
- pré-distorção pelo arco seno (M6): a tensão é escolhida para que o campo de cada MZM seja exatamente a profundidade de acionamento vezes o sinal. O arco seno só existe quando esse produto está entre −1 e 1, então o sinal é ceifado fora disso. Sem pré-distorção, a tensão é proporcional ao sinal e o campo segue o seno da tensão,
- atraso entre I e Q (skew) como uma fase linear na FFT do sinal I (M7),
- desbalanço de ganho e de fase de Q.

Com duas polarizações, a portadora é dividida meio a meio entre dois moduladores IQ, X e Y, como no VPI e no código do professor [3, M8]. A potência de saída é ajustada depois, pelo controle de potência [3, M9].

## Referências

[1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica (tradução de Fiber-Optic Communication Systems). Eq. 3.3.8 (potência por face), Eq. 3.3.14 (corrente), Eq. 3.4.1 (frequência instantânea) e seção 10.1.2 com a Fig. 10.3 (modulador IQ). Numeração do exemplar usado no projeto; conferir a edição.

[2] 'memory/docs/laser.md', seções 7 e 8: decisões de 2026-10-08 (modelos A e B, saída em duas polarizações, fase inicial sorteada), 2026-10-16 (corrente pela corrente de limiar) e 2026-10-22 (fase relativa à polarização).

[3] 'memory/docs/moduladores.md', seções 7 e 8: decisões M4 a M9.

[4] 'memory/docs/duvidas_abertas.md', dúvidas 2 (quem põe o canal na sua frequência), 10 (o que é a polarização do MZM) e 56 (excursão do acionamento do modulador IQ).

[5] 'memory/docs/sistema_imdd.md', decisões de 2026-11-12 (dúvida 49 e semente do canal), e notebook 07.

[6] 'memory/docs/sistema_coerente.md', seções 2 e 11.1.

[7] Documento de parâmetros da simulação WDM 400G ZR do VPI ('memory/reference/vpi/Documentacao_Parametros_Simulacao_WDM_400G_ZR (1).md'): sementes por canal, pulso de raiz do cosseno levantado e renormalização da saída.

[8] Código do professor ('draft.py'): conversor digital-analógico de Nyquist, MZM com braços desbalanceados e divisão da portadora entre as polarizações.

[9] 'kernels/README.md': mapeamento, pulso de Nyquist, MZM e equações de taxa, com as referências de cada um.
