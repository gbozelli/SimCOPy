# Kernels

## ssfm.py

### Comprimento efetivo do passo não linear

Comprimento efetivo do passo. A intensidade aqui é a do ponto médio (após meio passo linear), integrar exp(-alpha*z) exatamente no passo dá 2*sinh(alpha*dz/2)/alpha em vez de dz. Com beta2 = 0 isso torna a SPM exata, e com dispersão, mantém a segunda ordem com constante de erro menor. Sem isso, passos erravam a fase não linear.

### Sinal do termo de beta3

Agrawal, Eq. 2.4.4: beta(w) tem o termo (beta3/6)*(dw)^3, com dw a frequência óptica em relação à portadora. Na convenção do projeto (portadora exp(-i*w0*t)) o eixo da FFT é -dw: o termo cúbico troca de sinal, o quadrático não.

## birefringence.py

A fibra é dividida em seções de comprimento L_c (comprimento de correlação). Dentro de uma seção
a birrefringência é fixa, mas entre seções, a orientação é sorteada de novo, com uma matriz de Jones
aleatória.
O sorteio precisa ser uniforme entre todas as rotações possíveis (medida de Haar em SU(2)), se não
alguns estados de polarização ficam mais prováveis que outros. Uma matriz de SU(2) equivale a
um quatérnio unitário: um ponto (q0, q1, q2, q3) com q0² + q1² + q2² + q3² = 1, ou seja, um ponto
na hiperesfera S³. Quatro gaussianas independentes, divididas pela norma, dão um ponto uniforme nessa esfera, porque a gaussiana em quatro dimensões não tem direção preferida. A matriz é U = q0·I − i·(q1·σx + q2·σy + q3·σz).

Ref.: Banner et al., Phys. Rev. Applied, arXiv:2510.01212, Eq. 17 (método de quatérnios do BIFROST).
