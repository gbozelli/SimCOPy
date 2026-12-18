# %% [markdown]
# # 03: Moduladores
#
# No notebook anterior, vimos que modular o laser pela corrente gera chirp. A alternativa é deixar o laser em onda contínua, e colocar um modulador depois dele.
# Aqui vamos ver:
#
# - Como funciona o modulador de Mach-Zehnder (MZM)
# - Os pontos de operação
# - Quando ele gera chirp, e quando não gera
# - A extinção finita de um modulador real
# - OOK e BPSK, com um MZM
# - QPSK e 16QAM, com o modulador IQ
#
# Nos gráficos, a linha é a equação e os círculos são a simulação.

# %% [markdown]
# ## Modulador de Mach-Zehnder
#
# O MZM divide a luz em dois braços iguais. Em cada braço, uma tensão muda a fase da luz: com $V_\pi$, ela muda de $\pi$. No fim, os dois braços se juntam [1, Eq. 10.1.2 a 10.1.4]:
#
# $$\frac{A_{out}}{A_{in}} = \tfrac{1}{2}\left(e^{i\pi V_1/V_\pi} + e^{i\pi V_2/V_\pi}\right)
# = \cos\!\left[\frac{\pi(V_1-V_2)}{2V_\pi}\right]\exp\!\left[\frac{i\pi(V_1+V_2)}{2V_\pi}\right]$$
#
# Se as fases forem iguais, os braços se somam, e toda a luz sai. Se forem opostas, eles se cancelam, e não sai nada.
#
# A diferença entre as tensões controla a amplitude, e a soma controla a fase. No modo push-pull, um braço recebe o sinal e o outro recebe o mesmo sinal com o sinal trocado. A soma fica constante, e só a amplitude muda [1, Eq. 10.1.5]:
#
# $$\frac{P_{out}}{P_{in}} = \cos^2\!\left[\frac{\pi(2V - V_b)}{2V_\pi}\right]$$
#
# $V$ é o sinal, e $V_b$ é uma tensão constante, a polarização.

# %%
import numpy as np
import matplotlib.pyplot as plt
from simcopy.plotting import apply_style
apply_style()          # estilo das figuras: guia de figuras do TCC (src/simcopy/plotting.py)

from simcopy.components.tx.laser import CWLaser
from simcopy.config.components import CWLaserConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalGeometry, Waveform
from simcopy.core.units import C_LIGHT
from simcopy.kernels.tx.modulator import arcsin_predistortion, iq_field, mzm_field, push_pull

v_pi = 5.0                                             # [V]
f0 = C_LIGHT / 1550e-9                                 # [Hz]
power = 1e-3                                           # potência do laser [W]
sps = 100                                              # amostras por símbolo
bits = np.random.default_rng(3).integers(0, 2, 24)
grid = TimeGrid(sampling_rate=10e9 * sps, n_samples=bits.size * sps)       # 10 Gb/s
time = grid.time * 1e9                                 # [ns]
centers = np.arange(bits.size) * sps + sps // 2        # meio de cada símbolo

def mzm(v, bias, a1=0.5, a2=0.5):
    """O que o MZM em push-pull faz com o campo"""
    return mzm_field(1.0, *push_pull(v, bias), v_pi, a1, a2)

def nrz(symbols, edge=30):
    """Símbolos mantidos por um período inteiro, com subidas e descidas suaves"""
    return np.convolve(np.repeat(np.asarray(symbols, float), sps), np.ones(edge) / edge, "same")

def electrical(samples):
    """Sinal elétrico no formato do simcopy"""
    samples = np.atleast_2d(np.asarray(samples, complex))
    geometry = SignalGeometry(n_symbols=bits.size, bits_per_symbol=1, samples_per_symbol=sps, n_pol=1)
    return Waveform(samples=samples, grid=grid, domain=Domain.ELECTRICAL, geometry=geometry, channel_id=0)

def carrier(linewidth, seed=1):
    """Laser de onda contínua (notebook 02)"""
    laser = CWLaser(CWLaserConfig(power=power, linewidth=linewidth), f0, rng_role="tx_laser_phase")
    return laser(electrical(np.zeros(grid.n_samples)), SimContext(grid=grid, root_seed=seed)).samples[0]

# %% [markdown]
# ## Pontos de operação
#
# A polarização $V_b$ escolhe em que ponto da curva o sinal trabalha:
#
# - No máximo ($V_b = 0$), toda a luz passa quando o sinal é zero
# - Na quadratura ($V_b = V_\pi/2$), metade da luz passa, e a curva é quase uma reta em volta desse ponto. É o ponto usado no OOK
# - No nulo ($V_b = V_\pi$), nada passa. O campo pode ser positivo ou negativo, dependendo do sinal. É o ponto usado no BPSK e no modulador IQ

# %%
v = np.linspace(-v_pi, v_pi, 401)
points = {"máximo": (0.0, "blue"), "quadratura": (v_pi / 2, "red"), "nulo": (v_pi, "green")}

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for name, (bias, color) in points.items():
    expected = np.cos(np.pi * (2 * v - bias) / (2 * v_pi))
    simulated = mzm(v, bias)
    ax[0].plot(v, expected**2, color=color, label=name)
    ax[0].plot(v[::20], np.abs(simulated[::20])**2, "o", mfc="none", color=color)
    ax[0].plot(0, np.abs(mzm(0.0, bias))**2, "*", ms=13, color=color)
    ax[1].plot(v, expected, color=color, label=name)
    ax[1].plot(v[::20], simulated[::20].real, "o", mfc="none", color=color)
    print(f"{name}: maior diferença para a equação = {np.max(np.abs(simulated - expected)):.1e}")
ax[0].set(ylim=(-0.05, 1.35), xlabel="V [V]", ylabel="$P_{out}/P_{in}$", title="(a) potência (estrela: V = 0)")
ax[1].set(ylim=(-1.1, 1.6), xlabel="V [V]", ylabel="$A_{out}/A_{in}$", title="(b) campo")
for a in ax:
    a.legend(loc="upper center", ncols=3)
plt.tight_layout()
plt.show()

# %% [markdown]
# As três curvas são a mesma, só deslocada. Em (b), a curva do nulo muda de sinal em $V = 0$. Mudar o sinal do campo é o mesmo que mudar a fase em $\pi$, e é assim que o BPSK guarda a informação.

# %% [markdown]
# ## Chirp
#
# Em push-pull, a fase da saída é constante, e não há chirp. Mas também dá pra usar o MZM com o sinal em um braço só, e a outra tensão fixa. A soma das tensões não é mais constante, então a fase acompanha o sinal:
#
# $$\phi = \frac{\pi(V_1 + V_2)}{2V_\pi}$$
#
# Vamos comparar os dois casos com a mesma potência de saída. Com um braço só, o sinal precisa ter o dobro da tensão.

# %%
amplitude = 0.2 * v_pi                                 # sinal de -1 V a 1 V
signal = amplitude * (2 * nrz([0, 1, 1, 0, 0], edge=60) - 1)
t = np.arange(signal.size)                             # 1 ps por amostra
both_arms = mzm(signal, v_pi / 2)
v1, v2 = 2 * signal - v_pi / 4, v_pi / 4               # um braço só
one_arm = mzm_field(1.0, v1, v2, v_pi)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(t, np.abs(both_arms)**2, color="blue", label="push-pull")
ax[0].plot(t[::20], np.abs(one_arm[::20])**2, "o", mfc="none", color="red", label="um braço")
ax[1].plot(t, np.angle(both_arms), color="blue", label="push-pull")
ax[1].plot(t, np.pi * (v1 + v2) / (2 * v_pi), color="red", label="um braço")
ax[1].plot(t[::20], np.angle(one_arm[::20]), "o", mfc="none", color="red")
ax[0].set(xlabel="t [ps]", ylabel="$P_{out}/P_{in}$", title="(a) potência")
ax[1].set(xlabel="t [ps]", ylabel="fase [rad]", title="(b) fase")
for a in ax:
    a.legend()
plt.tight_layout()
plt.show()
print(f"variação da fase: push-pull = {np.ptp(np.angle(both_arms)):.2f} rad, um braço = {np.ptp(np.angle(one_arm)):.2f} rad")

# %% [markdown]
# A potência é a mesma nos dois casos, mas com um braço só a fase varia 1,26 rad entre o bit 0 e o bit 1. Enquanto a fase varia, a frequência também muda, e a dispersão da fibra transforma isso em distorção. Por isso usamos sempre o push-pull.

# %% [markdown]
# ## Extinção finita
#
# Em um modulador real, os dois braços não são exatamente iguais. Então eles nunca se cancelam por completo, e sempre sobra um pouco de luz no nulo. A razão entre a maior e a menor potência é a razão de extinção. Se os braços têm amplitudes $a_1$ e $a_2$:
#
# $$ER = \left(\frac{a_1 + a_2}{a_1 - a_2}\right)^2$$
#
# O código do professor [2] usa perdas de 2 dB e 3 dB nos braços. Vamos usar os mesmos valores.

# %%
a1, a2 = 0.5 * 10**(-2 / 20), 0.5 * 10**(-3 / 20)
equal, unequal = mzm(v, v_pi / 2), mzm(v, v_pi / 2, a1, a2)
expected = 20 * np.log10((a1 + a2) / (a1 - a2))
measured = 10 * np.log10(np.max(np.abs(unequal)**2) / np.min(np.abs(unequal)**2))
print(f"razão de extinção: simulação = {measured:.2f} dB, equação = {expected:.2f} dB")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(v, 10 * np.log10(np.abs(equal)**2 + 1e-12), color="blue", label="braços iguais")
ax[0].plot(v, 10 * np.log10(np.abs(unequal)**2), color="red", label="braços de 2 e 3 dB")
ax[1].plot(v, np.angle(equal), color="blue", label="braços iguais")
ax[1].plot(v, np.angle(unequal), color="red", label="braços de 2 e 3 dB")
ax[0].set(ylim=(-50, 12), xlabel="V [V]", ylabel="$P_{out}/P_{in}$ [dB]", title="(a) potência")
ax[1].set(xlim=(2, 5), ylim=(-0.5, 4.2), xlabel="V [V]", ylabel="fase [rad]", title="(b) fase perto do nulo")
for a in ax:
    a.legend(loc="upper center", ncols=2)
plt.tight_layout()
plt.show()

# %% [markdown]
# Com braços iguais, a potência vai a zero. Com braços diferentes, ela para 24,8 dB abaixo do máximo.
# A fase também muda: em vez de dar um salto no nulo, ela gira aos poucos. Então um modulador com extinção finita tem um pouco de chirp, mesmo em push-pull.
# No simcopy, não é preciso escolher as perdas de cada braço. A configuração pede a perda total e a razão de extinção, e o modulador calcula $a_1$ e $a_2$.

# %% [markdown]
# ## OOK
#
# No OOK, o bit 1 é luz, e o bit 0 é a ausência de luz. Colocamos o MZM na quadratura, e o sinal vai de $-a$ a $a$ em cada braço. Com $a = V_\pi/4$, a potência vai de zero ao máximo.
# Se o sinal for menor que isso, o bit 0 não chega a zero, e a extinção diminui:
#
# $$ER = \frac{\cos^2(\pi a/V_\pi - \pi/4)}{\cos^2(\pi a/V_\pi + \pi/4)}$$

# %%
x = nrz(bits)
light = carrier(linewidth=500e3)

def ook(a, arms=(0.5, 0.5)):
    return light * mzm(a * (2 * x - 1), v_pi / 2, *arms)

def extinction(field):
    """Razão entre a potência dos bits 1 e a dos bits 0 [dB]"""
    p = np.abs(field[centers])**2
    return 10 * np.log10(p[bits == 1].mean() / p[bits == 0].mean())

def expected_extinction(a):
    return 20 * np.log10(np.abs(np.cos(np.pi * a / v_pi - np.pi / 4) / np.cos(np.pi * a / v_pi + np.pi / 4)))

a_axis = np.linspace(0.05, 0.245, 100) * v_pi
a_points = np.array([0.05, 0.1, 0.15, 0.2, 0.24]) * v_pi

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(time, np.abs(ook(v_pi / 4))**2 * 1e3, color="blue", label="a = 0,25 $V_\\pi$")
ax[0].plot(time, np.abs(ook(0.1 * v_pi))**2 * 1e3, color="red", label="a = 0,10 $V_\\pi$")
ax[1].plot(a_axis / v_pi, expected_extinction(a_axis), color="blue", label="equação")
ax[1].plot(a_points / v_pi, [extinction(ook(a)) for a in a_points], "o", mfc="none", color="red", label="simulação")
ax[0].set(ylim=(-0.05, 1.3), xlabel="t [ns]", ylabel="potência [mW]", title="(a) saída do modulador")
ax[1].set(xlabel="$a/V_\\pi$", ylabel="extinção [dB]", title="(b) extinção pela tensão do sinal")
ax[0].legend(loc="upper right", ncols=2)
ax[1].legend()
plt.tight_layout()
plt.show()
for a in a_points:
    print(f"a = {a/v_pi:.2f} V_pi: extinção = {extinction(ook(a)):.2f} dB, equação = {expected_extinction(a):.2f} dB")
print(f"braços de 2 e 3 dB, a = 0.25 V_pi: extinção = {extinction(ook(v_pi/4, (a1, a2))):.2f} dB")

# %% [markdown]
# Com o sinal completo, a saída vai de 0 a 1 mW, que é a potência do laser. Não há pico de relaxação, como no laser de modulação direta: aqui a potência segue o sinal elétrico.
# A extinção cai rápido com a tensão. Com $a = 0{,}1\,V_\pi$, ela já é menor que 6 dB, e os dois níveis ficam próximos.

# %% [markdown]
# ## BPSK
#
# No BPSK, a informação está na fase: 0 ou $\pi$. Colocamos o MZM no nulo, onde o campo é $\sin(\pi V/V_\pi)$. Com $V = \pm V_\pi/2$, o campo vale $\pm 1$, e a potência é a mesma nos dois símbolos.
#
# Como agora a fase importa, o ruído de fase do laser também importa. Para ver isso em poucos símbolos, usamos uma largura de linha exagerada, de 50 MHz.

# %%
symbols = 2 * bits - 1
v_bpsk = v_pi / 2 * nrz(symbols)

fig, ax = plt.subplot_mosaic("AB;CC", figsize=(10, 7.6))
ax = list(ax.values())
for linewidth, marker, color in [(0.0, "o", "blue"), (50e6, "s", "red")]:
    light = carrier(linewidth, seed=2)
    field = light * np.exp(-1j * np.angle(light[0])) * mzm(v_bpsk, v_pi) / np.sqrt(power)
    ax[2].plot(field[centers].real, field[centers].imag, marker, ls="", mfc="none", color=color,
               label=f"{linewidth/1e6:.0f} MHz")
    if linewidth == 0:
        ax[0].plot(time, field.real, color=color)
        ax[1].plot(time, np.abs(field)**2, color=color)
        print(f"maior diferença para a equação: {np.max(np.abs(field - np.sin(np.pi * v_bpsk / v_pi))):.1e}")
ax[0].set(xlabel="t [ns]", ylabel="campo / $\\sqrt{P}$", title="(a) campo")
ax[1].set(xlabel="t [ns]", ylabel="potência / $P$", title="(b) potência")
ax[2].set(xlim=(-1.4, 1.4), ylim=(-1.4, 1.4), aspect="equal", xlabel="I", ylabel="Q", title="(c) constelação")
ax[2].legend(title="largura de linha")
plt.tight_layout()
plt.show()

# %% [markdown]
# O campo troca de sinal a cada troca de símbolo (a). No meio da troca ele passa por zero, e a potência também (b).
# Sem ruído de fase, os símbolos ficam em $\pm 1$. Com a largura de linha de 50 MHz, a constelação gira (c). Quem desfaz esse giro é o DSP do receptor coerente (notebook 08).

# %% [markdown]
# ## QPSK e 16QAM
#
# Com um MZM só, o campo fica sempre em uma reta. Para usar o plano todo, precisamos do modulador IQ: um MZM para a parte real (I), outro para a parte imaginária (Q), e uma fase de 90° entre eles [1, Fig. 10.3]:
#
# $$\frac{A_{out}}{A_{in}} = \tfrac{1}{2}\left[\sin\frac{\pi V_I}{V_\pi} + i\,\sin\frac{\pi V_Q}{V_\pi}\right]$$
#
# No QPSK, cada MZM recebe dois níveis. No 16QAM, quatro: $-3a$, $-a$, $a$ e $3a$.
# O problema é o seno. Ele só é uma reta para sinais pequenos, e com sinais grandes os níveis de fora ficam mais perto dos de dentro. Existem duas saídas: usar um sinal pequeno, e perder potência, ou distorcer o sinal antes, com o inverso do seno, para as duas distorções se cancelarem (pré-distorção):
#
# $$V = \frac{V_\pi}{\pi}\arcsin(s)$$
#
# com $s$ o nível desejado, de −1 a 1.

# %%
levels = np.array([-3, -1, 1, 3]) / 3
I, Q = (a.ravel() for a in np.meshgrid(levels, levels))
right_angle = np.pi / 2

def iq(v_i, v_q, angle=right_angle):
    """Modulador IQ, com os dois MZM no nulo"""
    return iq_field(1.0, v_i, v_q, v_pi, v_pi, angle)

full = v_pi / 2
cases = {
    "(a) sinal pequeno": iq(0.12 * full * I, 0.12 * full * Q),
    "(b) sinal completo": iq(full * I, full * Q),
    "(c) sinal completo, 5° de erro": iq(full * I, full * Q, right_angle + np.deg2rad(5)),
    "(d) sinal completo, com pré-distorção": iq(arcsin_predistortion(I, v_pi, 1.0), arcsin_predistortion(Q, v_pi, 1.0)),
}

fig, ax = plt.subplots(2, 2, figsize=(9.5, 9.5))
for a, (name, points) in zip(ax.flat, cases.items()):
    scale = np.max(points.real)
    a.plot(I, Q, "+", ms=13, color="black", label="ideal")
    a.plot(points.real / scale, points.imag / scale, "o", ms=8, mfc="none", color="blue", label="simulação")
    a.set(xlim=(-1.5, 1.5), ylim=(-1.5, 1.8), aspect="equal", xlabel="I", ylabel="Q", title=name)
    a.legend(loc="upper center", ncols=2)
    ratio = np.max(np.abs(points.real)) / np.min(np.abs(points.real))
    print(f"{name}: nível de fora / nível de dentro = {ratio:.2f}, potência média = {np.mean(np.abs(points)**2):.4f}")
plt.tight_layout()
plt.show()

qpsk = iq(full * np.array([1, -1, -1, 1]), full * np.array([1, 1, -1, -1]))
print("QPSK:", np.round(qpsk, 3))

# %% [markdown]
# No 16QAM ideal, o nível de fora é três vezes o de dentro. O que aconteceu em cada caso:
#
# - Com o sinal pequeno, a constelação fica certa, mas quase toda a potência se perde (a)
# - Com o sinal completo, a razão cai de 3 para 2. Os pontos de fora ficam mais próximos, e é mais fácil confundir um com o outro por causa do ruído (b)
# - Se a fase entre I e Q não for exatamente 90°, a constelação entorta (c)
# - Com a pré-distorção, a constelação volta a ser a ideal, sem perder tanta potência (d). É o que o simcopy usa por padrão

# %% [markdown]
# ## Os blocos do simcopy
#
# No simcopy, o laser com o MZM é o bloco `ExternalModulator`, e o modulador IQ é o `IQModulator`. Vamos conferir se eles dão o mesmo que as contas acima, com um modulador ideal (sem perda, e com extinção infinita).

# %%
from simcopy.components.tx.iq_modulator import IQModulator
from simcopy.components.tx.modulator import ExternalModulator
from simcopy.config.components import IQImpairments, IQMZMConfig, MZMConfig

ctx = SimContext(grid=grid, root_seed=1)
laser = CWLaserConfig(power=power, linewidth=500e3)

# OOK
ideal = MZMConfig(vpi=v_pi, vbias=v_pi / 2, insertion_loss_db=0.0, extinction_ratio_db=np.inf)
output = ExternalModulator(laser, ideal, f0, drive_amplitude=0.25)(electrical(x), ctx)
light = carrier(linewidth=500e3)
print(f"ExternalModulator: diferença = {np.max(np.abs(output.samples[0] - ook(v_pi / 4))) / np.sqrt(power):.1e}")

# 16QAM, com pré-distorção
rng = np.random.default_rng(5)
drive = nrz(rng.choice(levels, bits.size)) + 1j * nrz(rng.choice(levels, bits.size))
ideal = IQMZMConfig(insertion_loss_db=0.0, extinction_ratio_db=np.inf)   # sempre no nulo
source = CWLaser(laser, f0, rng_role="tx_laser_phase")(electrical(drive), ctx)
output = IQModulator(ideal, iq=IQImpairments(), drive_depth=1.0, predistortion=True)([source, electrical(drive)], ctx)
print(f"IQModulator: diferença = {np.max(np.abs(output.samples[0] - light * drive / 2)) / np.sqrt(power):.1e}")

# %% [markdown]
# Os dois blocos dão o mesmo resultado, a menos do arredondamento.
# As mesmas comparações estão nos testes automáticos do simcopy ('kernels/tx/tests/test_modulator.py', 'components/tx/tests/test_modulator.py' e 'components/tx/tests/test_iq_modulator.py').

# %% [markdown]
# ## Referências
#
# [1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica, 4ª ed. (2014): seções 3.4.2 e 10.1.2.
#
# [2] Arquivo 'draft.py' do professor, no repositório [DigitalCoherentSystemSimulator](https://github.com/gbozelli/DigitalCoherentSystemSimulator).
