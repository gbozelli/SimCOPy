# Components

Os componentes são os blocos do simulador: transmissor ('tx'), enlace óptico ('optical') e receptor ('rx'). Cada bloco junta a configuração do componente e as grandezas que derivam dela, e chama os kernels para transformar o sinal. As contas que mudam o sinal ficam em 'kernels', e as montagens que ligam os blocos em ordem ficam em 'pipelines'.

## base.py

O contrato de todo bloco [1]:
- é um objeto imutável, criado com a configuração, e não guarda estado entre chamadas,
- é chamado com o sinal de entrada e o contexto da simulação, e devolve o sinal de saída,
- tem um identificador, que nomeia a etapa nas montagens e é a chave do gerador aleatório do bloco, então o mesmo bloco com a mesma semente sorteia o mesmo ruído,
- declara a unidade da saída, usada só para pôr o eixo nos gráficos,
- não desenha, não imprime e não altera o sinal de entrada, sempre devolve um sinal novo.

Um bloco que recebe dois sinais (o modulador IQ, com a portadora e o sinal elétrico, e o receptor coerente, com o sinal e o oscilador local) recebe os dois numa lista, na ordem do bloco.

## Referências

[1] 'memory/docs/arquitetura.md', seção 5.3 (o padrão de bloco) e anexo A.1 (contrato de bloco).
