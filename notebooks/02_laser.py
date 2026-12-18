# %% [markdown]
# # 02: Laser
#
# O laser é a fonte de luz do transmissor. No simcopy existem dois modelos:
#
# - Equações de taxa: a corrente elétrica entra no laser, e a luz sai já modulada. É a modulação direta
# - Onda contínua: a potência é constante, e só a fase varia. É o laser usado com um modulador externo, e também o oscilador local do receptor coerente
#
# Aqui vamos ver:
#
# - A corrente mínima para o laser emitir
# - O que acontece quando ele liga
# - O quão rápido ele consegue ser modulado
# - De onde vem a largura de linha
# - O laser de onda contínua
# - Os dois blocos do simcopy, com um sinal de 10 Gb/s
#
# Como no notebook da fibra, nos gráficos a linha é a equação e os círculos são a simulação.

# %% [markdown]
# ## Equações de taxa
#
# Dentro do laser, a corrente coloca elétrons em um estado de energia maior (portadores). Quando um fóton passa, ele faz um desses elétrons descer e emitir outro fóton igual. Então temos duas quantidades que dependem uma da outra: a densidade de portadores $N$ e a densidade de fótons $S$. A terceira equação é a da fase $\phi$ da luz [1, Eq. 3.3.1, 3.3.2 e 3.3.16]:
#
# $$\frac{dS}{dt} = (G - \tau_p^{-1})\,S + R_{sp},\qquad
# \frac{dN}{dt} = \frac{I}{qV} - G\,S - \frac{N}{\tau_c},\qquad
# \frac{d\phi}{dt} = \frac{\alpha_H}{2}\left[g_c(N - N_{tr}) - \tau_p^{-1}\right]$$
#
# $$G = g_c\,(N - N_{tr})(1 - \varepsilon S)$$
#
# - $G$ é o ganho. Ele só é positivo se houver portadores suficientes ($N > N_{tr}$)
# - $1/\tau_p$ é a perda da cavidade: os fótons que saem pelos espelhos ou são absorvidos
# - $R_{sp}$ são os fótons emitidos espontaneamente, sem nenhum outro fóton por perto. São eles que começam a luz
# - $I/(qV)$ são os elétrons que a corrente coloca, e $N/\tau_c$ são os que se perdem sem virar luz útil
# - $\alpha_H$ liga a fase aos portadores: se $N$ varia, a frequência da luz varia junto. Isso é o chirp
# - $\varepsilon$ é a compressão de ganho: com muita luz, o ganho diminui um pouco
#
# O Agrawal escreve essas equações com o número total de fótons e portadores. Aqui elas estão divididas pelo volume $V$ da região ativa, que é a forma usada nos notebooks do professor, de onde vêm também os parâmetros do laser [2].

# %%
import dataclasses
import numpy as np
import matplotlib.pyplot as plt
from simcopy.plotting import apply_style
apply_style()          # estilo das figuras: guia de figuras do TCC (src/simcopy/plotting.py)

from simcopy.components.tx.laser import rate_equation_params
from simcopy.config.resolve import resolve_rate_equation_laser
from simcopy.config.components import RateEquationLaserConfig
from simcopy.core.units import C_LIGHT, Q_ELECTRON, facet_power
from simcopy.kernels.tx.laser.cw import cw_field
from simcopy.kernels.tx.laser.rate_equations import gain, integrate, steady_state
from simcopy.kernels.tx.laser.small_signal import (bandwidth_3db, linearize, modulation_response,
                                                   normalized_modulation_response)

f0 = C_LIGHT / 1550e-9                                 # frequência do laser [Hz]
config = RateEquationLaserConfig(
    cavity_length=300e-6, cavity_width=3e-6, cavity_height=0.2e-6, group_index=3.4,
    mirror_loss=2410.0, internal_loss=1510.0, differential_gain=4e-20,
    transparency_density=1.25e24, confinement=1.0, carrier_lifetime=2.1e-9,
    spontaneous_emission_factor=1.5, gain_compression=0.0, linewidth_enhancement=3.0)

laser = resolve_rate_equation_laser(config, f0)        # o que sai dos parâmetros: limiar, tau_p, ...
I_th = laser.threshold_current                         # [A]
params = rate_equation_params(config, laser)           # números que entram nas equações
# o mesmo laser com a compressão de ganho: 1e-7 por fóton, valor típico do Agrawal
params_eps = dataclasses.replace(params, gain_compression=1e-7 * laser.volume)

def output_power(s):
    """Potência que sai por um dos espelhos [W] (Agrawal, Eq. 3.3.8)"""
    return facet_power(s, laser.volume, laser.group_velocity, config.mirror_loss, laser.photon_energy)

print(f"corrente de limiar: {I_th*1e3:.2f} mA")
print(f"tempo de vida do fóton: {laser.photon_lifetime*1e12:.2f} ps")
print(f"inclinação acima do limiar: {laser.slope_efficiency:.3f} W/A")

# %% [markdown]
# ## Limiar e potência de saída
#
# O laser só começa a emitir quando o ganho fica igual à perda. A densidade de portadores em que isso acontece é $N_{th}$, e a corrente é a corrente de limiar $I_{th}$ [1, Eq. 3.3.6]:
#
# $$N_{th} = N_{tr} + \frac{1}{g_c\,\tau_p},\qquad I_{th} = \frac{q\,N_{th}\,V}{\tau_c}$$
#
# Com a corrente constante, nada mais varia, e as derivadas são zero. Se ignorarmos a emissão espontânea, ficam duas situações:
#
# - Abaixo do limiar, não há luz, e $N$ cresce com a corrente
# - Acima do limiar, $N$ para em $N_{th}$. Toda corrente a mais vira luz, e a potência é uma reta [1, Eq. 3.3.9 e 3.3.10]:
#
# $$P = \frac{\hbar\omega}{2q}\,\frac{\alpha_{mir}}{\alpha_{mir}+\alpha_{int}}\,(I - I_{th})$$
#
# A simulação resolve as equações completas, com a emissão espontânea.

# %%
current = np.linspace(1e-3, 100e-3, 100)               # [A]
steady = np.array([steady_state(i, params) for i in current])
n_sim, power_sim = steady[:, 0], output_power(steady[:, 1])
above = current > I_th
power_eq = np.where(above, laser.slope_efficiency * (current - I_th), 0.0)
n_eq = np.where(above, laser.threshold_density, config.carrier_lifetime * current / (Q_ELECTRON * laser.volume))

fig, ax = plt.subplot_mosaic("AB;CC", figsize=(10, 7.6))
ax = list(ax.values())
n_axis = np.linspace(0, 2e24, 100)
ax[0].plot(n_axis / 1e24, gain(n_axis, 0.0, params) / 1e12, color="blue", label="ganho")
ax[0].axhline(1 / laser.photon_lifetime / 1e12, color="red", label="perda")
ax[0].axvline(laser.threshold_density / 1e24, color="gray", lw=1, label="$N_{th}$")
ax[0].set(xlabel="N [10²⁴ m⁻³]", ylabel="taxa [10¹² 1/s]", title="(a) ganho e perda")
ax[1].plot(current * 1e3, n_eq / 1e24, color="blue", label="equação")
ax[1].plot(current[::4] * 1e3, n_sim[::4] / 1e24, "o", mfc="none", color="red", label="simulação")
ax[1].set(xlabel="I [mA]", ylabel="N [10²⁴ m⁻³]", title="(b) portadores")
ax[2].plot(current * 1e3, power_eq * 1e3, color="blue", label="equação")
ax[2].plot(current[::4] * 1e3, power_sim[::4] * 1e3, "o", mfc="none", color="red", label="simulação")
ax[2].set(xlabel="I [mA]", ylabel="potência [mW]", title="(c) potência de saída")
for a in ax:
    a.legend()
plt.tight_layout()
plt.show()
error = np.abs(power_sim[above] / power_eq[above] - 1)
print(f"maior diferença acima do limiar: {error.max():.1e}, em {current[above][error.argmax()]*1e3:.0f} mA")

# %% [markdown]
# A reta do ganho cruza a perda exatamente em $N_{th}$. Nesse ponto, os portadores param de crescer (b) e a luz começa a crescer (c).
# A pequena diferença perto do limiar é a emissão espontânea, que a equação ignora e a simulação não.

# %% [markdown]
# ## Ligando o laser
#
# Agora o laser começa desligado, sem portadores e sem fótons, e a corrente sobe de uma vez em $t = 0$.
# Primeiro os portadores precisam encher até $N_{th}$. Como quase não há luz até lá, dá pra calcular esse tempo:
#
# $$t_d = \tau_c \ln\frac{I}{I - I_{th}}$$
#
# Só depois disso a luz aparece.

# %%
dt = 1e-12                                             # a simulação usa passos de 0,1 ps dentro de cada amostra
t = np.arange(20_000) * dt

fig, ax = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
for I, color in zip([10e-3, 30e-3, 60e-3], ["black", "blue", "red"]):
    n_t, s_t, _ = integrate(np.full(t.size, I), dt, params, 0.0, 0.0)
    ax[0].plot(t * 1e9, n_t / 1e24, color=color, label=f"{I*1e3:.0f} mA")
    ax[1].plot(t * 1e9, output_power(s_t) * 1e3, color=color, label=f"{I*1e3:.0f} mA")
    ax[2].semilogy(t * 1e9, np.maximum(s_t, 1.0), color=color, label=f"{I*1e3:.0f} mA")
    if I > I_th:
        delay = config.carrier_lifetime * np.log(I / (I - I_th))
        final = steady_state(I, params)[1]
        half = t[np.argmax(s_t > 0.5 * final)]
        ax[0].axvline(delay * 1e9, color=color, ls=":", lw=1)
        print(f"{I*1e3:.0f} mA: portadores no limiar em {delay*1e12:.0f} ps (equação), "
              f"luz na metade do valor final em {half*1e12:.0f} ps")
ax[0].axhline(laser.threshold_density / 1e24, color="gray", lw=1, label="$N_{th}$")
ax[0].set(xlim=(0, 6), ylabel="N [10²⁴ m⁻³]", title="(a) portadores (pontilhado: $t_d$)")
ax[1].set(ylabel="potência [mW]", title="(b) potência de saída")
ax[2].set(xlabel="t [ns]", ylabel="S [m⁻³]", ylim=(1e12, 1e23), title="(c) fótons, em escala logarítmica")
ax[0].legend(loc="lower right", ncols=4)
for a in ax[1:]:
    a.legend(loc="right")
plt.tight_layout()
plt.show()

# %% [markdown]
# O que dá pra ver:
#
# - Com 10 mA, o laser fica abaixo do limiar, e não emite
# - Com 30 e 60 mA, $N$ cruza $N_{th}$ no tempo calculado, mas a luz só aparece uns 60 a 110 ps depois. Ela começa com muito poucos fótons, os da emissão espontânea, e precisa crescer várias ordens de grandeza (c)
# - Enquanto a luz não aparece, os portadores passam do limiar. Quando ela cresce, gasta esse excesso de uma vez, e forma um pico. Depois os portadores caem, a luz diminui, e tudo se repete cada vez mais fraco até assentar
#
# Essas são as oscilações de relaxação.

# %% [markdown]
# ## Oscilações de relaxação
#
# Para uma variação pequena em torno do valor final, a frequência dessa oscilação é conhecida [1, Eq. 3.3.20 e 3.3.21]:
#
# $$\Omega_R = \sqrt{G\,g_c S - \frac{(\Gamma_P - \Gamma_N)^2}{4}},\qquad
# \Gamma_P = \frac{R_{sp}}{S} + \varepsilon G S,\qquad \Gamma_N = \frac{1}{\tau_c} + g_c S$$
#
# Quanto mais luz no laser ($S$ maior), mais rápida é a oscilação. Para medir, deixamos o laser estável, aumentamos a corrente em 1 mA e contamos o tempo entre os cruzamentos por zero.

# %%
def relaxation_frequency(I):
    """Frequência de relaxação pela equação [Hz]"""
    s = steady_state(I, params)[1]
    g = 1 / params.photon_lifetime - params.spontaneous_emission_rate / s
    gamma_p = params.spontaneous_emission_rate / s + params.gain_compression * g * s
    gamma_n = 1 / params.carrier_lifetime + params.gain_coefficient * s
    return np.sqrt(g * params.gain_coefficient * s - (gamma_p - gamma_n)**2 / 4) / (2 * np.pi)

def small_step(I, n_samples=8000):
    """Resposta do laser a um aumento de 1 mA, e a frequência da oscilação"""
    n_0, s_0 = steady_state(I - 1e-3, params)
    _, s_t, _ = integrate(np.full(n_samples, I), dt, params, n_0, s_0)
    x = s_t - steady_state(I, params)[1]
    k = np.where(np.diff(np.sign(x)) != 0)[0][:9]
    crossings = k * dt - x[k] * dt / (x[k + 1] - x[k])
    return x / abs(x[0]), 1 / (2 * np.mean(np.diff(crossings)))

bias = np.array([25e-3, 31e-3, 45e-3, 60e-3, 80e-3])
I_axis = np.linspace(22e-3, 85e-3, 60)
responses = [small_step(I) for I in bias]

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for k, color in [(1, "blue"), (3, "red")]:
    ax[0].plot(t[:1500] * 1e9, responses[k][0][:1500], color=color, label=f"{bias[k]*1e3:.0f} mA")
ax[1].plot(I_axis * 1e3, [relaxation_frequency(I) / 1e9 for I in I_axis], color="blue", label="equação")
ax[1].plot(bias * 1e3, [r[1] / 1e9 for r in responses], "o", mfc="none", color="red", label="simulação")
ax[0].set(xlabel="t [ns]", ylabel="variação da luz [u.a.]", title="(a) resposta a +1 mA")
ax[1].set(xlabel="I [mA]", ylabel="frequência [GHz]", title="(b) frequência de relaxação")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()
for I, (_, f) in zip(bias, responses):
    print(f"{I*1e3:.0f} mA: {f/1e9:.2f} GHz, equação = {relaxation_frequency(I)/1e9:.2f} GHz")

# %% [markdown]
# A frequência medida segue a equação. A pequena diferença, de 0,1%, vem do tamanho do passo da simulação.
# Com mais corrente, a oscilação é mais rápida e some mais cedo.

# %% [markdown]
# ## Banda de modulação
#
# A pergunta agora é: até que frequência a luz consegue acompanhar a corrente? Para responder, colocamos uma corrente constante e, em cima dela, uma senoide bem pequena. Para cada frequência, medimos o quanto a luz oscila, em relação ao que ela oscila em frequência baixa. Essa razão é $H(f)$.
# A banda é a frequência em que $|H|$ cai pela metade, ou 3 dB [1, Eq. 3.3.22 e 3.3.23].
#
# Daqui em diante usamos a compressão de ganho. Nas correntes altas ela faz diferença.

# %%
def measure_response(f, I, amplitude=0.05e-3):
    """Variação da luz pela variação da corrente, na frequência f"""
    step = 0.5e-12
    n_settle = int(round(3e-9 / step))                 # espera o laser assentar
    n_periods = max(4, int(np.ceil(2e-9 * f)))
    n_measure = int(round(n_periods / f / step))
    time = np.arange(n_settle + n_measure + 1) * step
    n_0, s_0 = steady_state(I, params_eps)
    _, s_t, _ = integrate(I + amplitude * np.sin(2 * np.pi * f * time), step, params_eps, n_0, s_0,
                          max_step=0.05e-12)
    keep = slice(n_settle, n_settle + n_measure)
    s_t, time = s_t[keep], time[keep]
    return 2 * np.abs(np.mean((s_t - s_t.mean()) * np.exp(-2j * np.pi * f * time))) / amplitude

f_axis = np.linspace(0.05e9, 30e9, 400)
f_points = np.array([1, 3, 5, 8, 11, 14, 18, 22, 26, 30]) * 1e9

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for I, color in zip([30e-3, 60e-3, 90e-3], ["blue", "red", "green"]):
    low_frequency = np.abs(modulation_response(0.0, I, params_eps))
    measured = np.array([measure_response(f, I) for f in f_points]) / low_frequency
    expected = np.abs(normalized_modulation_response(f_axis, I, params_eps))
    ax[0].plot(f_axis / 1e9, 10 * np.log10(expected), color=color, label=f"{I*1e3:.0f} mA")
    ax[0].plot(f_points / 1e9, 10 * np.log10(measured), "o", mfc="none", color=color)
    error = np.abs(measured / np.abs(normalized_modulation_response(f_points, I, params_eps)) - 1).max()
    print(f"{I*1e3:.0f} mA: banda = {bandwidth_3db(I, params_eps)/1e9:.1f} GHz, "
          f"maior diferença entre equação e simulação = {error*100:.1f}%")
ax[0].axhline(-3, color="gray", lw=1)
x = np.sqrt((I_axis - I_th) * 1e3)
ax[1].plot(x, [bandwidth_3db(I, params) / 1e9 for I in I_axis], color="black", ls="--", label="sem compressão de ganho")
ax[1].plot(x, [bandwidth_3db(I, params_eps) / 1e9 for I in I_axis], color="blue", label="com compressão de ganho")
ax[0].set(ylim=(-10, 8), xlabel="f [GHz]", ylabel="|H| [dB]", title="(a) resposta do laser")
ax[1].set(xlabel=r"$\sqrt{I - I_{th}}$ [mA$^{1/2}$]", ylabel="banda [GHz]", title="(b) banda de 3 dB")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# A resposta é plana no começo, tem um pico perto da frequência de relaxação, e depois cai rápido. O laser não consegue acompanhar uma corrente mais rápida que a própria oscilação dele.
# Então, para modular mais rápido, é só aumentar a corrente. A banda cresce com $\sqrt{I - I_{th}}$ [1, Eq. 3.3.24], mas a compressão de ganho limita esse crescimento (b).

# %% [markdown]
# ## Pulso de corrente
#
# Nas duas últimas seções a variação da corrente era pequena. Em um sinal real ela é grande, e não há mais uma equação para comparar. Vamos só olhar o que acontece.
# A corrente fica em $I_{th}$ e sobe para $3I_{th}$ durante 200 ps. Além da potência, olhamos o chirp, que é a variação da frequência da luz [1, Eq. 3.4.1]:
#
# $$\delta\nu = \frac{1}{2\pi}\frac{d\phi}{dt}$$
#
# Positivo é mais azul, e negativo é mais vermelho.

# %%
fine = 0.1e-12
time = np.arange(12_000) * fine
start, duration = 0.2e-9, 200e-12
I_t = np.where((time >= start) & (time < start + duration), 3 * I_th, I_th)
n_t, s_t, phase = integrate(I_t, fine, params_eps, *steady_state(I_th, params_eps))
power = output_power(s_t)
chirp = np.gradient(phase, fine) / (2 * np.pi)
final_power = output_power(steady_state(3 * I_th, params_eps)[1])

fig, ax = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True)
ax[0].plot(time * 1e12, I_t / I_th, color="black")
ax[1].plot(time * 1e12, power * 1e3, color="blue")
ax[1].axhline(final_power * 1e3, color="gray", ls="--", label="potência se a corrente não voltasse")
ax[2].plot(time * 1e12, chirp / 1e9, color="red")
ax[0].set(ylabel="$I/I_{th}$", title="(a) corrente")
ax[1].set(ylabel="potência [mW]", title="(b) potência de saída")
ax[2].set(xlabel="t [ps]", ylabel=r"$\delta\nu$ [GHz]", title="(c) chirp")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"pico de {power.max()*1e3:.1f} mW, {(time[power.argmax()] - start)*1e12:.0f} ps depois da corrente subir")
print(f"pico / potência final: {power.max()/final_power:.1f}")
print(f"chirp antes do pulso: {chirp[100]/1e9:.2f} GHz")

# %% [markdown]
# A saída é bem diferente da corrente:
#
# - Durante uns 65 ps quase não há luz. Depois ela cresce de uma vez, e o pico é 3,6 vezes maior que a potência final
# - O chirp é positivo enquanto há portadores sobrando, e negativo quando a luz gasta esses portadores. Depois do pulso ele demora mais de 1 ns para sumir, pois o excesso ou a falta de portadores some na escala do tempo de vida deles (2,1 ns)
# - Antes do pulso o chirp já não é zero, e sim −0,64 GHz. Com a corrente constante, a frequência da luz tem um pequeno desvio que depende da corrente. O bloco do simcopy desconta esse desvio, para o laser ficar na frequência do canal

# %% [markdown]
# ## Ruído e largura de linha
#
# Mesmo com a corrente constante, a luz do laser não é perfeita. Cada fóton emitido espontaneamente entra com uma fase qualquer, e faz a potência e a fase flutuarem um pouco. Para simular isso, somamos uma força aleatória em cada equação, a força de Langevin [1, Eq. 3.3.25 a 3.3.28].
#
# A flutuação da fase é a mais importante para nós, pois é ela que dá a largura de linha do laser. A fase anda para um lado e para o outro, e a variância dela cresce com o tempo. Quanto mais rápido ela cresce, maior a largura de linha [1, Eq. 3.3.37]:
#
# $$\sigma_\phi^2(\tau) \approx 2\pi\,\Delta\nu\,\tau, \qquad \Delta\nu = \frac{R_{sp}(1 + \alpha_H^2)}{4\pi S}$$
#
# Para medir, simulamos 2000 lasers iguais, cada um com o seu ruído, e calculamos a variância da fase entre eles.

# %%
def run_lasers(I, p, n_samples, step=0.5e-12, n_lasers=2000):
    """Fase de vários lasers iguais, com ruídos diferentes"""
    n_0, s_0 = steady_state(I, p)
    _, _, phase = integrate(np.full(n_samples, I), step, p, np.full(n_lasers, n_0), np.full(n_lasers, s_0),
                            max_step=step, rng=np.random.default_rng(0))
    return phase

def measure_linewidth(I, p, step=0.5e-12, n_groups=10):
    """Largura de linha pelo crescimento da variância da fase em 1 ns, e a incerteza dela [Hz]"""
    settle = 1 / linearize(I, p).gamma_r               # tempo das oscilações de relaxação
    k0 = int(np.ceil(5 * settle / step))
    k1 = k0 + int(np.ceil(3 * settle / step))
    k2 = k1 + int(round(1e-9 / step))
    phase = run_lasers(I, p, k2 + 1, step)
    before, after = phase[:, k1] - phase[:, k0], phase[:, k2] - phase[:, k0]
    def estimate(a, b):
        return (np.var(b) - np.var(a)) / ((k2 - k1) * step) / (2 * np.pi)
    groups = [estimate(a, b) for a, b in zip(np.split(before, n_groups), np.split(after, n_groups))]
    return estimate(before, after), np.std(groups) / np.sqrt(n_groups)

# (a) potência e fase de um laser só
I = 2 * I_th
n_0, s_0 = steady_state(I, params)
_, s_t, phase_t = integrate(np.full(30_000, I), fine, params, n_0, s_0, max_step=fine,
                            rng=np.random.default_rng(1))
time = np.arange(s_t.size) * fine

# (b) largura de linha em várias correntes, com e sem a ligação entre fase e portadores
no_alpha = dataclasses.replace(params, linewidth_enhancement=0.0)
ratios = np.array([1.5, 2, 3, 4, 6])
photons = np.array([steady_state(r * I_th, params)[1] for r in ratios])
power = output_power(photons)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot(time * 1e9, (s_t / s_0 - 1) * 100, color="blue", lw=0.8)
right = ax[0].twinx()
right.plot(time * 1e9, phase_t - phase_t[0], color="red", lw=1.2)
right.set_ylabel("fase [rad]", color="red")
right.grid(False)
ax[0].set(xlabel="t [ns]", title="(a) um laser em $2I_{th}$")
ax[0].set_ylabel("variação da potência [%]", color="blue")
for p, alpha_h, color in [(params, 3, "blue"), (no_alpha, 0, "green")]:
    expected = laser.spontaneous_emission_rate * (1 + alpha_h**2) / (4 * np.pi * photons)
    measured = np.array([measure_linewidth(r * I_th, p) for r in ratios])
    ax[1].loglog(power * 1e3, expected / 1e6, color=color, label=rf"$\alpha_H$ = {alpha_h}")
    ax[1].errorbar(power * 1e3, measured[:, 0] / 1e6, measured[:, 1] / 1e6, fmt="o", mfc="none", color=color)
    if alpha_h == 3:
        for r, m, e in zip(ratios, measured, expected):
            print(f"{r:.1f} I_th: largura de linha = {m[0]/1e6:.2f} ± {m[1]/1e6:.2f} MHz, equação = {e/1e6:.2f} MHz")
ax[1].set_xticks([2, 5, 10, 20], [2, 5, 10, 20])
ax[1].tick_params(axis="x", which="minor", labelbottom=False)
ax[1].set(xlabel="potência [mW]", ylabel="largura de linha [MHz]", title="(b) largura de linha")
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"flutuação da potência em 2 I_th: {np.std(s_t / s_0 - 1)*100:.1f}%")

# %% [markdown]
# A potência flutua só 1,3%, enquanto a fase anda sem parar.
# A largura de linha cai quando a potência aumenta, pois a mesma emissão espontânea pesa menos em um campo maior. A medida concorda com a equação dentro da incerteza (barras), que vem do número de lasers simulados.
# As duas retas ficam separadas por um fator 10, que é $1 + \alpha_H^2$. Ou seja, a maior parte da largura de linha não vem direto da emissão espontânea, e sim do caminho mais longo: ela mexe nos portadores, e os portadores mexem na fase.
#
# Uma limitação do modelo: em lasers reais, a largura de linha para de cair a partir de uns 10 mW [1, Fig. 3.15]. Aqui ela continua caindo.

# %% [markdown]
# ## Laser de onda contínua
#
# Quando a modulação é feita fora do laser, a corrente é constante, e não precisamos simular $N$ e $S$. Basta a potência $P$ e a largura de linha $\Delta\nu$:
#
# $$E(t) = \sqrt{P}\,e^{i\phi(t)}$$
#
# A fase $\phi$ é um passeio aleatório: a cada amostra, ela dá um passo sorteado. A variância cresce com o tempo, como na seção anterior, e o espectro é uma curva lorentziana, com largura $\Delta\nu$ na metade da altura:
#
# $$\langle\Delta\phi^2(\tau)\rangle = 2\pi\,\Delta\nu\,\tau,\qquad
# S(f) \propto \frac{1}{1 + (2f/\Delta\nu)^2}$$
#
# Vamos usar 10 MHz, um valor exagerado, para caber em uma janela curta.

# %%
linewidth, sampling_rate, n_samples, n_runs = 10e6, 1e9, 2**14, 100
rng = np.random.default_rng(0)
fields = np.array([cw_field(n_samples, 1 / sampling_rate, 1e-3, linewidth, 0.0, rng) for _ in range(n_runs)])
phase = np.unwrap(np.angle(fields), axis=1)
delays = np.array([1, 2, 5, 10, 20, 50, 100, 200])     # [amostras]
measured = np.array([np.mean((phase[:, d:] - phase[:, :-d])**2) for d in delays])
expected = 2 * np.pi * linewidth * delays / sampling_rate

f = np.fft.fftshift(np.fft.fftfreq(n_samples, 1 / sampling_rate))
spectrum = np.fft.fftshift(np.mean(np.abs(np.fft.fft(fields, axis=1))**2, axis=0))
lorentzian = 1 / (1 + (2 * f / linewidth)**2)
spectrum *= lorentzian.sum() / spectrum.sum()          # mesma potência total nas duas curvas

fig, ax = plt.subplot_mosaic("AB;CC", figsize=(10, 7.6))
ax = list(ax.values())
for k in range(3):
    ax[0].plot(np.arange(3000) / sampling_rate * 1e6, phase[k, :3000])
ax[1].loglog(delays / sampling_rate * 1e9, expected, color="blue", label="equação")
ax[1].loglog(delays / sampling_rate * 1e9, measured, "o", mfc="none", color="red", label="simulação")
ax[2].plot(f / 1e6, 10 * np.log10(spectrum), color="red", lw=0.8, label="média de 100 simulações")
ax[2].plot(f / 1e6, 10 * np.log10(lorentzian), color="blue", label="equação")
ax[0].set(xlabel="t [µs]", ylabel="fase [rad]", title="(a) fase de três lasers")
ax[1].set(xlabel=r"$\tau$ [ns]", ylabel=r"variância da fase [rad²]", title="(b) variância da fase")
ax[2].set(xlim=(-100, 100), ylim=(-30, 8), xlabel="f [MHz]", ylabel="espectro [dB]", title="(c) espectro")
ax[1].legend()
ax[2].legend(loc="upper right")
plt.tight_layout()
plt.show()
print(f"maior diferença na variância: {np.max(np.abs(measured / expected - 1))*100:.1f}%")

# %% [markdown]
# A diferença na variância é estatística, e diminui com mais simulações. A potência não muda com esse ruído, só a fase. Por isso ele quase não atrapalha um sistema IMDD, mas precisa ser corrigido no receptor coerente.

# %% [markdown]
# ## Os blocos do simcopy
#
# Os dois lasers do simcopy são os blocos `DirectModulatedLaser` e `CWLaser`. Eles recebem um sinal elétrico e devolvem a luz, sempre com duas polarizações (a segunda fica em zero).
#
# No laser de modulação direta, o sinal elétrico $x(t)$, que vai de 0 a 1, vira a corrente
#
# $$I(t) = I_b + I_m\,x(t)$$
#
# Aqui, $I_b = 1{,}2\,I_{th}$ e $I_m = 1{,}8\,I_{th}$, então a corrente vai de 1,2 a 3 vezes o limiar. O sinal é OOK a 10 Gb/s.

# %%
from simcopy.components.tx.imdd_driver import NRZDriver
from simcopy.components.tx.laser import CWLaser, DirectModulatedLaser
from simcopy.components.tx.mapper import Mapper
from simcopy.config.components import CWLaserConfig, ElectricalFilterConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Bits, SignalGeometry

bit_rate, sps, n_bits = 10e9, 100, 256                 # 100 amostras por bit: 1 ps
bits = np.random.default_rng(3).integers(0, 2, n_bits)
grid = TimeGrid(bit_rate * sps, n_bits * sps)
ctx = SimContext(grid=grid, root_seed=1)
geometry = SignalGeometry(n_symbols=n_bits, bits_per_symbol=1, samples_per_symbol=sps, n_pol=1)
driver = NRZDriver(bit_rate, ElectricalFilterConfig(filter_order=4, bandwidth_factor=1.0), channel_id=0)
x = driver(Mapper("OOK", bit_rate)(Bits(bits[None, :].astype(np.uint8), geometry), ctx), ctx)

direct = DirectModulatedLaser(dataclasses.replace(config, gain_compression=params_eps.gain_compression),
                              f0, bias_ratio=1.2, modulation_ratio=1.8, noise=True)
with_noise = direct(x, ctx)
without_noise = dataclasses.replace(direct, noise=False)(x, ctx)
continuous = CWLaser(CWLaserConfig(power=with_noise.power, linewidth=1e6), f0, rng_role="tx_laser_phase")(x, ctx)

time = grid.time * 1e9
field = without_noise.samples[0]
chirp = -np.gradient(np.unwrap(np.angle(field)), grid.dt) / (2 * np.pi)    # o campo do simcopy é exp(-i·phi)

fig, ax = plt.subplots(3, 1, figsize=(10, 7.5), sharex=True)
ax[0].plot(time, direct.current(x) / I_th, color="black")
ax[1].plot(time, np.abs(with_noise.samples[0])**2 * 1e3, color="blue", label="modulação direta")
ax[1].plot(time, np.abs(continuous.samples[0])**2 * 1e3, color="green", label="onda contínua")
ax[2].plot(time, chirp / 1e9, color="red")
ax[0].set(xlim=(0, 2.5), ylabel="$I/I_{th}$", title="(a) corrente")
ax[1].set(ylabel="potência [mW]", title="(b) potência de saída")
ax[2].set(xlabel="t [ns]", ylabel=r"$\delta\nu$ [GHz]", title="(c) chirp da modulação direta")
ax[1].legend(loc="upper right")
plt.tight_layout()
plt.show()
print(f"formato da saída: {with_noise.samples.shape}, potência média: {with_noise.power*1e3:.2f} mW")
print(f"pico de potência: {np.abs(field).max()**2*1e3:.1f} mW, chirp de {chirp.min()/1e9:.0f} a {chirp.max()/1e9:.0f} GHz")

# %% [markdown]
# A luz segue os bits, mas não é uma cópia da corrente: cada subida tem um pico de relaxação, e a frequência varia junto.
#
# ### Espectro
#
# Para ver o peso do chirp, comparamos o laser de modulação direta com um campo de mesma potência e fase constante. É o que um modulador externo perfeito faria com a mesma forma de pulso. Como referência, entra também o laser de onda contínua.

# %%
window = np.hanning(grid.n_samples)                    # evita o salto entre o fim e o começo da janela
order = np.argsort(grid.optical_frequency)
f = grid.optical_frequency[order]

def power_spectrum(field):
    return np.abs(np.fft.fft(field * window))[order]**2 / np.sum(window)**2

def occupied_band(field):
    """Faixa em torno da portadora que tem 99% da potência [Hz]"""
    power = power_spectrum(field)
    by_distance = np.argsort(np.abs(f))
    total = np.cumsum(power[by_distance])
    return 2 * np.abs(f[by_distance][np.argmax(total >= 0.99 * total[-1])])

fig, ax = plt.subplots(figsize=(8, 4.2))
cases = [(with_noise.samples[0], "modulação direta", "blue"),
         (np.abs(field), "mesma potência, sem chirp", "red"),
         (continuous.samples[0], "onda contínua", "green")]
for samples, name, color in cases:
    smooth = np.convolve(power_spectrum(samples), np.ones(26) / 26, mode="same")      # média em 1 GHz
    ax.plot(f / 1e9, 10 * np.log10(smooth * 1e3 + 1e-30), color=color, label=name)
    print(f"{name}: 99% da potência em {occupied_band(samples)/1e9:.1f} GHz")
ax.set(xlim=(-60, 60), ylim=(-90, 10), xlabel="f [GHz]", ylabel="potência [dBm]", title="espectro óptico")
ax.legend(loc="upper left")
plt.tight_layout()
plt.show()

# %% [markdown]
# A modulação direta ocupa 85 GHz, 3,4 vezes mais que a mesma forma de pulso sem chirp. O espectro também não é simétrico: a maior parte vai para o azul, por causa das subidas.
# Na fibra, um espectro mais largo sofre mais com a dispersão, e os pulsos alargam mais. Por isso a modulação direta é pouco usada a partir de uns 5 Gb/s [1, seção 3.4.2]. Para taxas maiores, o laser fica em onda contínua, e quem modula é um dispositivo separado. É o assunto do próximo notebook.
#
# As mesmas comparações estão nos testes automáticos do simcopy ('kernels/tx/laser/tests' e 'components/tx/tests/test_laser.py').

# %% [markdown]
# ## Referências
#
# [1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica, 4ª ed. (2014): cap. 3.
#
# [2] Notebook '2_Laser_sources' do professor, no repositório [DigitalCoherentSystemSimulator](https://github.com/gbozelli/DigitalCoherentSystemSimulator).
