# Components

Os componentes são os blocos do simulador: transmissor ('tx'), enlace óptico ('link'), receptor ('rx') e medida ('measurement'). Cada bloco junta a configuração do componente e as grandezas que derivam dela, e chama os kernels para transformar o sinal. As contas que mudam o sinal ficam em 'kernels', e as montagens que ligam os blocos em ordem ficam em 'pipelines'.

## base.py

O contrato de todo bloco [1]:
- é um objeto imutável, criado com a configuração, e não guarda estado entre chamadas,
- é chamado com o sinal de entrada e o contexto da simulação, e devolve o sinal de saída,
- tem um identificador, que nomeia a etapa nas montagens e é a chave do gerador aleatório do bloco, então o mesmo bloco com a mesma semente sorteia o mesmo ruído,
- declara a unidade da saída, usada só para pôr o eixo nos gráficos,
- não desenha, não imprime e não altera o sinal de entrada, sempre devolve um sinal novo.

Um bloco que recebe dois sinais (o modulador IQ, com a portadora e o sinal elétrico, e o receptor coerente, com o sinal e o oscilador local) recebe os dois numa lista, na ordem do bloco.

## Argumentos sem padrão

O padrão de um valor que o usuário escolhe fica só na configuração ('config/README.md', seção io.py). Por isso, nos blocos e nos kernels:
- o argumento que vem da configuração não tem padrão: quem monta o bloco (as montagens ou um notebook) passa o valor. Onde dá, o bloco recebe o objeto de configuração inteiro, como o receptor cego, que recebe o `DSPConfig`,
- os padrões que ficam são neutros, e não mudam nada quando ausentes: desvio de frequência 0, β₃ = 0, corrente de escuro 0, braços iguais, sem banda de sinal (a grade toda),
- o `id` é obrigatório nos blocos que sorteiam pela chave do `id` (fibra, amplificador, fotodiodo e receptor coerente), e o `rng_role` no laser CW: dois blocos criados sem eles num notebook teriam a mesma sequência aleatória,
- escolhas numéricas internas, que o usuário não configura, são constantes com nome no módulo do kernel (`MAX_SUBSTEP`, `MIN_STEP`, `DECISION_SCALE_ITERATIONS`, `CHUNK`).

O teste 'tests/test_config_arguments.py' percorre os blocos e kernels e confere as duas listas.

## Referências

[1] 'memory/docs/arquitetura.md', seção 5.3 (o padrão de bloco) e anexo A.1 (contrato de bloco).
