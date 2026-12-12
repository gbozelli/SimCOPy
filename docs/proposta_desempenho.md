# Desempenho: onde vai o tempo e como reduzir. Proposta para discussão (2026-11-24)

Pergunta de partida: quanto tempo leva uma varredura do cenário 400ZR (DP-16QAM, 4 canais,
receptor cego) de 0 a 15 dBm com 2^18 símbolos, como o VPI, e como reduzir esse tempo. Nada daqui
foi implementado. Os números marcados como medidos foram medidos nesta máquina (8 núcleos,
NVIDIA GeForce GTX 1650 de 4 GB). Os outros são estimativas e precisam ser medidos depois de cada
mudança.

## 1. Quanto leva hoje

Medido com 2^14 símbolos por ponto, sem outra coisa rodando na máquina (resultados das rodadas de
`scripts/compara_vpi.py`): de 10 a 21 s por ponto entre 0 e 18 dBm, a maioria perto de 15 s, em
120 a 140 km. Com outra coisa disputando a CPU, o tempo chegou a triplicar. Em 19 e 20 dBm o passo
da fibra encurta e cada ponto passou de 4 minutos.

Estimado para 2^18 símbolos (16 vezes mais; a FFT cresce um pouco mais que linear): uns 4 a 5 min
por ponto, de 1 a 1,5 hora para os 16 pontos de 0 a 15 dBm de um comprimento, e de 5 a 7 horas
para os cinco comprimentos.

## 2. Onde vai o tempo (perfil medido)

Um ponto de 125 km a 10 dBm, 2^14 símbolos, receptor cego, com `cProfile`. O profiler deixa tudo
mais lento (39 s no total), mas as proporções valem.

| Parte | Tempo | Fração |
|---|---|---|
| Fibra (`kernels/ssfm.py`, `propagate`) | 29,6 s | 77 % |
| ... FFTs (1.893 chamadas a `numpy.fft`, um núcleo) | 13,7 s | |
| ... refazer o operador linear `exp(...)` a cada meio passo (`_linear_half`) | 9,0 s | |
| ... parte não linear e PMD (`apply_dgd_freq`, `apply_rotation`) | ~8 s | |
| DSP cego (`kernels/dsp.py`, `blind_receiver`) | 5,5 s | 14 % |
| ... busca cega de fase | 3,0 s | |
| ... equalizador adaptativo (laço em Python, `_adapt`) | 2,2 s | |
| Importar scipy e o resto (uma vez por execução) | ~2,5 s | |

A fibra deu 219 passos em 125 km, com 8 FFTs por passo: em cada meio passo linear, uma FFT e uma
inversa para cada polarização.

## 3. O que otimizar

Do mais barato ao mais caro. Os itens 1 a 5 não mudam a física: o resultado fica idêntico (ou
igual dentro do erro de arredondamento). Os itens 6 a 8 trocam precisão por velocidade e só valem
depois de passar nos testes de física 01 a 05 e de comparar com o resultado atual.

| # | Mudança | Onde | Ganho estimado | Risco |
|---|---|---|---|---|
| 1 | Rodar os pontos de uma varredura em paralelo, um processo por ponto | `pipelines/runner.py` (`sweep`) | 6 a 7 vezes na varredura, com 8 núcleos | nenhum na física; com 2^18 cada processo usa 1 a 2 GB de RAM |
| 2 | Calcular o operador `exp(...)` só quando o passo muda | `kernels/ssfm.py` | uns 25 % da fibra | nenhum |
| 3 | Juntar o segundo meio passo linear de um passo com o primeiro do seguinte, e fazer a FFT das duas polarizações numa chamada só | `kernels/ssfm.py` | de 8 para cerca de 4 FFTs por passo, até 2 vezes na fibra | baixo; é o truque padrão do SSFM simétrico (a rotação da PMD não depende da frequência e pode ir no meio) |
| 4 | `scipy.fft` com vários núcleos (`workers`) no lugar de `numpy.fft` | `kernels/ssfm.py` e filtros | FFT de 2 a 4 vezes mais rápida | nenhum; não combina com o item 1 (os núcleos ou fazem a FFT de um ponto, ou rodam um ponto cada): serve para quem roda um ponto só, como a interface |
| 5 | Compilar com Numba o laço do equalizador adaptativo e a busca de fase | `kernels/dsp.py` | DSP de 5 s para 1 a 2 s | baixo |
| 6 | complex64 no lugar de complex128 | todo o caminho do sinal | 1,5 a 2 vezes | médio: validar a precisão |
| 7 | 8 amostras por símbolo na grade, em vez de 16 | configuração do cenário | 2 vezes na fibra e no transmissor | médio: conferir que a banda dos 4 canais, com o alargamento não linear, cabe (regra de Nyquist do `validate`) |
| 8 | Critério do passo mais folgado (hoje 0,5° de fase não linear por passo) | `kernels/ssfm.py` | proporcional ao número de passos | alto: muda a precisão |

## 4. Quanto cairia (estimativa)

Tomando um ponto de hoje como 100 (77 de fibra, 14 de DSP, 9 do resto):

| Com | Um ponto | Varredura de 0 a 15 dBm, 2^18, nesta máquina |
|---|---|---|
| nada (hoje) | 100 | 1 a 1,5 h |
| itens 2, 3 e 5 | ~45 | |
| mais o item 1 | | ~5 a 8 min |
| mais o item 6 | ~27 | ~3 a 5 min |
| mais o item 7 | ~17 | ~2 a 3 min |
| mais o item 8 (se der para dobrar o passo) | ~12 | ~1,5 a 2 min |

Os itens não se multiplicam perfeitamente, e com vários processos a memória vira gargalo. O ganho
de cada um só se sabe medindo.

## 5. Em outros PCs

O tempo depende sobretudo do número de núcleos (por causa do item 1), da velocidade de cada núcleo
e da memória. Estimativa da varredura com tudo implementado:

| Máquina | Varredura |
|---|---|
| esta (8 núcleos) | ~2 a 3 min |
| notebook comum (4 núcleos, 8 GB) | ~5 a 10 min |
| notebook fraco ou antigo (2 núcleos) | ~15 a 25 min |
| workstation (16 núcleos ou mais, 32 GB) | ~1 a 2 min |

Para a interface (entregável de março de 2027): ver quantos núcleos e quanta memória o PC tem
(`os.cpu_count()`, RAM livre) para escolher quantos pontos rodar ao mesmo tempo; estimar o tempo
antes de começar, a partir de um ponto curto; deixar cancelar; e rodar a simulação fora do fio da
janela.

## 6. GPU

O SSFM é quase todo FFT e conta elemento a elemento, o tipo de trabalho que a GPU faz bem. O caminho
mais simples é o CuPy, que imita a interface do numpy (`cupy.fft.fft` no lugar de `numpy.fft.fft`):
o laço da fibra roda inteiro na GPU e o campo só volta para a CPU no fim. É o que o OptiCommPy faz
no SSFM e na busca de fase. O DSP fica na CPU, com Numba.

Estimativa nesta máquina (GTX 1650, 4 GB, complex64): a fibra de um ponto com 2^18 símbolos cai de
uns 3,5 min para 5 a 10 s, e a varredura de 0 a 15 dBm leva 1 a 2 min, com os pontos em sequência
na GPU. Empata com a CPU de 8 núcleos otimizada, sem precisar de muitos núcleos nem afrouxar a
física.

Limites:

- precisão: as GeForce fazem dupla precisão (complex128) a cerca de 1/32 da velocidade da simples;
  o ganho só aparece com complex64, então o item 6 é pré-requisito;
- só NVIDIA: no Windows, AMD e Intel ficam de fora na prática; a GPU tem que ser opcional, com volta
  automática para a CPU;
- memória de vídeo: 4 GB cabem um ponto de 2^18, não vários ao mesmo tempo;
- instalação: o CuPy precisa casar com a versão do CUDA do driver, e no executável da interface ele
  e as bibliotecas do CUDA somam centenas de MB (talvez dois instaladores, "com GPU" e "só CPU");
- decisão D-10 (`docs/decisoes.md`): hoje está decidido "sem GPU por enquanto; não escrever
  abstração de backend". A GPU exige mudar essa decisão e escolher numpy ou CuPy num ponto só do
  código, sem `if` espalhado pelos kernels.

## 7. Ordem proposta

1. Itens 1 a 5, na CPU: valem em qualquer PC e não mudam a física.
2. Validar complex64 (item 6) contra os testes de física 01 a 05 e contra os resultados atuais.
3. Se ainda faltar velocidade, os itens 7 e 8, cada um validado do mesmo jeito.
4. GPU como opção, só no laço do SSFM, depois que a interface estiver de pé.

Antes e depois de cada mudança: medir o mesmo ponto (125 km, 10 dBm, 2^14) e a varredura, e
registrar aqui. Toda mudança em `kernels/ssfm.py` passa nos testes de física com o resultado igual
dentro de uma tolerância declarada.

## 8. Decisões pedidas

- Fazer os itens 1 a 5 agora, ou depois da revisão do código?
- Aceitar complex64 e 8 amostras por símbolo como padrão, se a validação passar?
- Rever a D-10 para permitir a GPU como opção?
