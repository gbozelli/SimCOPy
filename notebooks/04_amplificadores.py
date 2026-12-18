# %% [markdown]
# # 04: Amplificadores
#
# Depois de 100 km de fibra, sobra 1% da potência do sinal. O amplificador óptico (EDFA) devolve essa potência sem precisar converter o sinal para elétrico. O preço é que ele também coloca ruído.
# Aqui vamos ver:
#
# - Como o EDFA coloca ruído no sinal
# - A OSNR antes e depois do amplificador
# - O que acontece em uma cadeia de amplificadores
# - A SNR depois do fotodetector, e o que é a figura de ruído
# - O bloco do simcopy
#
# Nos gráficos, a linha é a equação e os círculos são a simulação.

# %% [markdown]
# ## Modelo do EDFA
#
# O EDFA faz duas coisas: multiplica a potência pelo ganho $G$, e soma ruído:
#
# $$A_{out}(t) = \sqrt{G}\,A_{in}(t) + n(t)$$
#
# O ruído vem da emissão espontânea, a mesma que faz o laser começar a emitir. Um fóton emitido espontaneamente no começo da fibra dopada é amplificado no resto dela, e sai junto com o sinal. Por isso ele se chama emissão espontânea amplificada (ASE).
# A ASE tem a mesma potência em todas as frequências e nas duas polarizações. A densidade dela, em cada polarização, é [1, Eq. 7.2.11]:
#
# $$S_{ASE} = n_{sp}\,h\nu\,(G - 1)$$
#
# - $h\nu$ é a energia de um fóton
# - $n_{sp}$ diz o quanto o amplificador é ruidoso. O melhor valor possível é 1
#
# O fabricante não informa $n_{sp}$, e sim a figura de ruído $F_n$. Uma sai da outra [1, Eq. 7.2.15]:
#
# $$F_n = 2n_{sp}\left(1 - \frac{1}{G}\right) + \frac{1}{G}$$
#
# Com ganho alto, $F_n \approx 2n_{sp}$. Então o melhor amplificador possível tem figura de ruído de 2, ou 3 dB.

# %%
import numpy as np
import matplotlib.pyplot as plt
from simcopy.plotting import apply_style
apply_style()          # estilo das figuras: guia de figuras do TCC (src/simcopy/plotting.py)

from simcopy.core.grid import TimeGrid
from simcopy.core.units import (H_PLANCK, Q_ELECTRON, db_per_m_to_np_per_m, db_to_lin, dbm_to_w,
                                lin_to_db, w_to_dbm)
from simcopy.kernels.link.amplifier import amplify, ase_psd, nsp_from_noise_figure
from simcopy.kernels.link.fiber.ssfm import FiberKernelParams, propagate

f0 = 193.1e12                                          # [Hz]
photon_energy = H_PLANCK * f0                          # [J]
grid = TimeGrid(sampling_rate=100e9, n_samples=2**18)
fs, n = grid.sampling_rate, grid.n_samples
f = grid.freq

def ase_density(gain_db, noise_figure_db):
    """Densidade da ASE em cada polarização [W/Hz]"""
    gain = db_to_lin(gain_db)
    return ase_psd(nsp_from_noise_figure(db_to_lin(noise_figure_db), gain), gain, f0)

def edfa(field, gain_db, noise_figure_db, seed):
    return amplify(field, db_to_lin(gain_db), ase_density(gain_db, noise_figure_db), fs,
                   np.random.default_rng(seed))

def continuous_wave(power):
    """Laser de potência constante, só na polarização X"""
    field = np.zeros((2, n), dtype=complex)
    field[0] = np.sqrt(power)
    return field

nothing = np.zeros((2, n), dtype=complex)

def band_power(field, bandwidth):
    """Potência das duas polarizações dentro de uma banda em torno da portadora [W]"""
    inside = np.abs(np.fft.fftfreq(field.shape[1], 1 / fs)) < bandwidth / 2
    return np.sum(np.abs(np.fft.fft(field, axis=1)[:, inside])**2) / field.shape[1]**2

# %% [markdown]
# ## Ruído de ASE
#
# Para ver só o ruído, ligamos um amplificador de 20 dB, com figura de ruído de 5 dB, sem nada na entrada.

# %%
output = edfa(nothing, 20, 5, seed=0)
density = ase_density(20, 5)
spectrum = np.abs(np.fft.fftshift(np.fft.fft(output, axis=1), axes=1))**2 / (n * fs)
spectrum = spectrum.reshape(2, 256, -1).mean(axis=2)   # média, para a curva não ficar ruidosa demais
f_blocks = np.fft.fftshift(f).reshape(256, -1).mean(axis=1)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for k, (name, color) in enumerate([("X", "red"), ("Y", "green")]):
    ax[0].plot(f_blocks * 1e-9, spectrum[k] / density, ".", color=color, label=f"polarização {name}")
    print(f"polarização {name}: potência = {np.mean(np.abs(output[k])**2)*1e6:.3f} µW, equação = {density*fs*1e6:.3f} µW")
ax[0].axhline(1, color="blue", label="equação")
amplitude = output[0].real / np.sqrt(density * fs / 2)
x = np.linspace(-4, 4, 200)
ax[1].hist(amplitude, bins=80, density=True, color="0.8", label="simulação")
ax[1].plot(x, np.exp(-x**2 / 2) / np.sqrt(2 * np.pi), color="blue", label="gaussiana")
ax[0].set(ylim=(0.8, 1.5), xlabel="f [GHz]", ylabel="densidade / $S_{ASE}$", title="(a) espectro da ASE")
ax[1].set(xlabel="amplitude / desvio padrão", ylabel="densidade", title="(b) parte real do campo")
ax[0].legend(loc="upper center", ncols=2)
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# O espectro é plano, e igual nas duas polarizações. A amplitude segue uma gaussiana.
# Mesmo que o sinal esteja em uma polarização só, a saída do amplificador tem ruído nas duas.

# %% [markdown]
# ## OSNR
#
# A OSNR é a razão entre a potência do sinal e a da ASE. Como a ASE ocupa todas as frequências, precisamos dizer em que banda ela é medida. O costume é usar 12,5 GHz (0,1 nm). Com as duas polarizações:
#
# $$\mathrm{OSNR} = \frac{G\,P_{in}}{2\,S_{ASE}\,\Delta\nu_{ref}}$$
#
# Com ganho alto, essa conta vira uma regra simples, em dB:
#
# $$\mathrm{OSNR} \approx 58 + P_{in} - F_n$$
#
# com $P_{in}$ em dBm. O 58 vem da energia do fóton e da banda de 12,5 GHz.
#
# Se o sinal já chega com ruído, o amplificador aumenta os dois igualmente, e soma mais ASE:
#
# $$\frac{1}{\mathrm{OSNR}_{out}} = \frac{1}{\mathrm{OSNR}_{in}} + \frac{2\,S_{ASE}\,\Delta\nu_{ref}}{G\,P_{in}}$$

# %%
reference_band = 12.5e9

def measure_osnr(p_in, gain_db, noise_figure_db, seed, input_noise=nothing):
    """OSNR na saída [dB]. O ruído é medido sozinho, com os mesmos sorteios"""
    noise = edfa(input_noise, gain_db, noise_figure_db, seed)
    total = edfa(continuous_wave(p_in) + input_noise, gain_db, noise_figure_db, seed)
    signal = np.sum(np.mean(np.abs(total - noise)**2, axis=1))
    return lin_to_db(signal / band_power(noise, reference_band))

def noise_with_osnr(p_in, osnr_db, seed):
    """Ruído branco nas duas polarizações, com a OSNR pedida"""
    sigma = np.sqrt(p_in / db_to_lin(osnr_db) / (2 * reference_band) * fs / 2)
    rng = np.random.default_rng(seed)
    return sigma * (rng.standard_normal((2, n)) + 1j * rng.standard_normal((2, n)))

fig, ax = plt.subplot_mosaic("AB;CC", figsize=(10, 7.6))
ax = list(ax.values())

# (a) espectro na saída
output = edfa(continuous_wave(dbm_to_w(-20)), 20, 5, seed=1)
spectrum = np.fft.fftshift(np.sum(np.abs(np.fft.fft(output, axis=1))**2, axis=0)) / n**2
ax[0].axvspan(-reference_band / 2e9, reference_band / 2e9, color="0.88", label="12,5 GHz")
ax[0].plot(np.fft.fftshift(f)[::8] * 1e-9, w_to_dbm(spectrum[::8]), color="red", lw=0.6)
ax[0].axhline(w_to_dbm(2 * ase_density(20, 5) * fs / n), color="blue", label="$2S_{ASE}$")
ax[0].set(xlim=(-30, 30), ylim=(-105, 10), xlabel="f [GHz]", ylabel="potência [dBm]", title="(a) saída, $P_{in}$ = −20 dBm")

# (b) e (c) OSNR pela potência e pela OSNR de entrada
p_axis, p_points = np.linspace(-40, 0, 50), np.array([-40, -30, -20, -10, 0])
osnr_axis, osnr_points = np.linspace(10, 50, 50), np.array([15, 25, 35, 45])
for noise_figure, color in zip([3.5, 5.0, 7.0], ["blue", "red", "green"]):
    added = 2 * ase_density(20, noise_figure) * reference_band / db_to_lin(20)         # ruído, visto na entrada [W]
    label = f"$F_n$ = {noise_figure} dB".replace(".", ",")
    ax[1].plot(p_axis, lin_to_db(dbm_to_w(p_axis) / added), color=color, label=label)
    measured = [measure_osnr(dbm_to_w(p), 20, noise_figure, seed=10 + k) for k, p in enumerate(p_points)]
    ax[1].plot(p_points, measured, "o", mfc="none", color=color)
    p_in = dbm_to_w(-20)
    ax[2].plot(osnr_axis, -lin_to_db(1 / db_to_lin(osnr_axis) + added / p_in), color=color, label=label)
    measured = [measure_osnr(p_in, 20, noise_figure, seed=200 + k, input_noise=noise_with_osnr(p_in, o, 100 + k))
                for k, o in enumerate(osnr_points)]
    ax[2].plot(osnr_points, measured, "o", mfc="none", color=color)
ax[2].plot(osnr_axis, osnr_axis, "--", color="black", label="sem amplificador")
ax[1].set(xlabel="$P_{in}$ [dBm]", ylabel="OSNR na saída [dB]", title="(b) entrada sem ruído")
ax[2].set(xlabel="OSNR na entrada [dB]", ylabel="OSNR na saída [dB]", title="(c) entrada com ruído, −20 dBm")
ax[0].legend(loc="upper right")
ax[1].legend()
ax[2].legend()
plt.tight_layout()
plt.show()
expected = lin_to_db(db_to_lin(20) * dbm_to_w(-20) / (2 * ase_density(20, 5) * reference_band))
print(f"-20 dBm, figura de ruído de 5 dB: OSNR = {measure_osnr(dbm_to_w(-20), 20, 5, seed=1):.2f} dB, "
      f"equação = {expected:.2f} dB, regra = {58 - 20 - 5} dB")

# %% [markdown]
# O que dá pra ver:
#
# - O sinal é uma linha só, e a ASE é um piso em volta dela (a)
# - Cada dB a menos na entrada é um dB a menos de OSNR. O ruído não depende do sinal, então um sinal fraco sai pior (b)
# - Se a entrada já é muito ruidosa, o amplificador quase não piora a OSNR. Se ela é limpa, quem manda é o ruído do amplificador (c)

# %% [markdown]
# ## Cadeia de amplificadores
#
# Em um enlace longo, colocamos um amplificador depois de cada trecho de fibra, com o ganho igual à perda do trecho. O sinal sempre volta à mesma potência, mas o ruído de cada amplificador vai se somando. Depois de $N_A$ amplificadores [1, Eq. 7.4.1]:
#
# $$\mathrm{OSNR} = \frac{P_{in}}{2\,N_A\,S_{ASE}\,\Delta\nu_{ref}}$$
#
# Então cada vez que o número de amplificadores dobra, a OSNR cai 3 dB.
# Usamos 0 dBm na entrada, fibra de 0,2 dB/km e figura de ruído de 5 dB.

# %%
alpha = db_per_m_to_np_per_m(0.2e-3)
short_grid = TimeGrid(sampling_rate=fs, n_samples=2**16)

def chain(length, n_amplifiers, seed):
    """OSNR depois de cada amplificador da cadeia [dB]"""
    gain_db = 0.2e-3 * length
    rng = np.random.default_rng(seed)
    noise = np.zeros((2, short_grid.n_samples), dtype=complex)             # basta propagar o ruído
    osnr = []
    for _ in range(n_amplifiers):
        noise = propagate(noise, short_grid.omega, FiberKernelParams(length, 0.0, 0.0, alpha), max_step=5e3, max_phase_deg=0.5)
        noise = amplify(noise, db_to_lin(gain_db), ase_density(gain_db, 5), fs, rng)
        osnr.append(lin_to_db(dbm_to_w(0) / band_power(noise, reference_band)))
    return np.array(osnr)

def expected_chain(length, n_amplifiers):
    return lin_to_db(dbm_to_w(0) / (2 * n_amplifiers * ase_density(0.2e-3 * length, 5) * reference_band))

count = np.arange(1, 21)
total_length = 2400e3
lengths = np.linspace(20e3, 150e3, 100)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for k, (length, color) in enumerate(zip([40e3, 80e3, 120e3], ["blue", "red", "green"])):
    ax[0].semilogx(count, expected_chain(length, count), color=color, label=f"trechos de {length*1e-3:.0f} km")
    ax[0].semilogx(count, chain(length, 20, seed=300 + k), "o", mfc="none", color=color)
ax[1].plot(lengths * 1e-3, expected_chain(lengths, total_length / lengths), color="blue", label="equação")
points = np.array([40e3, 60e3, 80e3, 120e3])
measured = [chain(length, int(total_length / length), seed=int(length))[-1] for length in points]
ax[1].plot(points * 1e-3, measured, "o", mfc="none", color="red", label="simulação")
ax[0].set_xticks([1, 2, 5, 10, 20], [1, 2, 5, 10, 20])
ax[0].set(ylim=(10, 56), xlabel="número de amplificadores", ylabel="OSNR [dB]", title="(a) OSNR ao longo da cadeia")
ax[1].set(xlabel="comprimento de cada trecho [km]", ylabel="OSNR no fim [dB]", title="(b) enlace de 2400 km")
ax[0].legend(loc="upper right")
ax[1].legend()
plt.tight_layout()
plt.show()
for length, m in zip(points, measured):
    print(f"trechos de {length*1e-3:.0f} km, {total_length/length:.0f} amplificadores: OSNR no fim = {m:.1f} dB")

# %% [markdown]
# Para a mesma distância total, é melhor ter muitos trechos curtos do que poucos trechos longos (b). Com trechos de 40 km, são três vezes mais amplificadores que com 120 km, e mesmo assim a OSNR é uns 11 dB maior. Isso acontece porque o ganho cresce de forma exponencial com o comprimento do trecho, e o ruído cresce junto com o ganho.
# Na prática, cada amplificador custa caro, então se escolhe um meio-termo, como 80 km.

# %% [markdown]
# ## SNR elétrica e figura de ruído
#
# A figura de ruído é definida depois do fotodetector: é o quanto a SNR elétrica piora por causa do amplificador, se o detector for ideal [1, Eq. 7.2.8]:
#
# $$F_n = \frac{\mathrm{SNR}_{in}}{\mathrm{SNR}_{out}}, \qquad \mathrm{SNR}_{in} = \frac{P_{in}}{2h\nu\,\Delta f}$$
#
# com $\Delta f$ a banda elétrica do receptor. Na entrada, o único ruído é o de disparo do detector, que aparece no próximo notebook.
# Na saída, o detector responde à potência, que é o módulo do campo ao quadrado. Então o sinal e a ASE são multiplicados um pelo outro, e aparecem dois ruídos novos [1, Eq. 7.5.7 e 7.5.8]:
#
# $$\sigma^2_{sinal-ASE} = 4R^2\,G P_{in}\,S_{ASE}\,\Delta f,\qquad
# \sigma^2_{ASE-ASE} = 4R^2\,S_{ASE}^2\,\Delta f\,(\Delta\nu - \Delta f/2)$$
#
# $R$ é a responsividade do detector, e $\Delta\nu$ é a banda do filtro óptico antes dele. Vamos usar um filtro óptico de 50 GHz e uma banda elétrica de 5 GHz. Esses dois ruídos saem da simulação, e o de disparo é somado pela equação.

# %%
optical_band, electrical_band = 50e9, 5e9
responsivity = Q_ELECTRON / photon_energy              # detector ideal: um elétron por fóton

def photocurrent(field):
    """Corrente do detector ideal, com o filtro óptico e o elétrico"""
    filtered = np.fft.ifft(np.fft.fft(field, axis=1) * (np.abs(f) <= optical_band / 2), axis=1)
    current = responsivity * np.sum(np.abs(filtered)**2, axis=0)
    return np.fft.ifft(np.fft.fft(current) * (np.abs(f) <= electrical_band)).real

def expected_noise(p_in, gain, density):
    """Variâncias sinal-ASE, ASE-ASE e de disparo [A²]"""
    signal_ase = 4 * responsivity**2 * gain * p_in * density * electrical_band
    ase_ase = 4 * responsivity**2 * density**2 * electrical_band * (optical_band - electrical_band / 2)
    shot = 2 * Q_ELECTRON * responsivity * (gain * p_in + 2 * density * optical_band) * electrical_band
    return signal_ase, ase_ase, shot

def measured_noise(p_in, gain, density, seed):
    total = np.var(photocurrent(amplify(continuous_wave(p_in), gain, density, fs, np.random.default_rng(seed))))
    ase_ase = np.var(photocurrent(amplify(nothing, gain, density, fs, np.random.default_rng(seed))))
    return total - ase_ase, ase_ase

def noise_figure(p_in, gain, density, signal_ase, ase_ase):
    """SNR da entrada dividida pela da saída [dB]"""
    shot = expected_noise(p_in, gain, density)[2]
    snr_in = p_in / (2 * photon_energy * electrical_band)
    snr_out = (responsivity * gain * p_in)**2 / (signal_ase + ase_ase + shot)
    return lin_to_db(snr_in / snr_out)

gain, density = db_to_lin(20), ase_density(20, 5)
p_axis, p_points = np.linspace(-60, -10, 60), np.array([-60, -50, -40, -30, -20, -10])
signal_ase, ase_ase, shot = expected_noise(dbm_to_w(p_axis), gain, density)
measured = np.array([measured_noise(dbm_to_w(p), gain, density, seed=400 + k) for k, p in enumerate(p_points)])

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].semilogy(p_axis, signal_ase, color="blue", label="sinal-ASE")
ax[0].semilogy(p_axis, np.full(p_axis.size, ase_ase), color="red", label="ASE-ASE")
ax[0].semilogy(p_axis, shot, "--", color="black", label="disparo")
ax[0].semilogy(p_points, measured[:, 0], "o", mfc="none", color="blue")
ax[0].semilogy(p_points, measured[:, 1], "o", mfc="none", color="red")
ax[0].set(xlabel="$P_{in}$ [dBm]", ylabel="variância da corrente [A²]", title="(a) ruídos depois do detector")

# figura de ruído medida, para uma configurada de 5 dB
gain_axis, gain_points = np.linspace(1.5, 30, 100), np.array([3, 6, 10, 15, 20, 30])
p_in = dbm_to_w(-20)
choices = {"equação completa": (lambda g: ase_density(g, 5), "blue"),
           "$n_{sp} = F_n/2$": (lambda g: ase_psd(db_to_lin(5) / 2, db_to_lin(g), f0), "red")}
for name, (density_of, color) in choices.items():
    expected = [noise_figure(p_in, db_to_lin(g), density_of(g), *expected_noise(p_in, db_to_lin(g), density_of(g))[:2])
                for g in gain_axis]
    points = [noise_figure(p_in, db_to_lin(g), density_of(g), *measured_noise(p_in, db_to_lin(g), density_of(g), 600 + g))
              for g in gain_points]
    ax[1].plot(gain_axis, expected, color=color, label=name)
    ax[1].plot(gain_points, points, "o", mfc="none", color=color)
    print(f"{name}: figura de ruído medida de {min(points):.2f} a {max(points):.2f} dB")
ax[1].set(ylim=(2, 6), xlabel="G [dB]", ylabel="figura de ruído medida [dB]", title="(b) figura de ruído configurada de 5 dB")
ax[0].legend()
ax[1].legend(loc="lower right")
plt.tight_layout()
plt.show()

# %% [markdown]
# O ruído sinal-ASE cresce com o sinal, e o ASE-ASE é sempre o mesmo. Com potências normais, quem domina é o sinal-ASE, e o ruído de disparo fica abaixo dele (a).
# Em (b), a figura de ruído medida é a que configuramos, com qualquer ganho. Isso só funciona com a equação completa do começo do notebook. O código do professor [2] usa a aproximação $n_{sp} = F_n/2$, e com ganho baixo o amplificador fica melhor do que deveria: com 3 dB de ganho, a figura de ruído cai para uns 3,2 dB. Acima de 15 dB de ganho, as duas são praticamente iguais.

# %% [markdown]
# ## O bloco do simcopy
#
# No simcopy, o amplificador é o bloco `Amplifier`. Ele pode ser usado de dois jeitos: com um ganho fixo, ou com uma potência de saída fixa, em que o ganho é calculado a partir da potência que chega.
# Vamos conferir os dois com o sinal de −20 dBm.

# %%
from simcopy.components.link.amplifier import Amplifier
from simcopy.config.link import AmplifierConfig
from simcopy.core.context import SimContext
from simcopy.core.signals import Domain, SignalGeometry, Waveform

geometry = SignalGeometry(n_symbols=n // 16, bits_per_symbol=1, samples_per_symbol=16, n_pol=2)
x = Waveform(samples=continuous_wave(dbm_to_w(-20)), grid=grid, domain=Domain.OPTICAL, geometry=geometry, channel_id=0)
ctx = SimContext(grid=grid, root_seed=1)
configs = {"ganho fixo de 20 dB": AmplifierConfig(mode="fixed_gain", gain_db=20, noise_figure_db=5),
           "saída fixa de 0 dBm": AmplifierConfig(mode="target_output_power", output_power=1e-3, noise_figure_db=5)}
for name, amplifier_config in configs.items():
    amplifier = Amplifier(amplifier_config, f0, n_channels=1, id="amplifier")
    output = amplifier(x, ctx).samples
    noise = output - np.sqrt(amplifier.gain(x)) * x.samples
    osnr = lin_to_db(amplifier.gain(x) * x.power / band_power(noise, reference_band))
    print(f"{name}: ganho = {lin_to_db(amplifier.gain(x)):.1f} dB, OSNR = {osnr:.1f} dB")

# %% [markdown]
# Para essa entrada, os dois jeitos dão o mesmo ganho, e a OSNR é a da equação (33 dB).
# As mesmas comparações estão nos testes automáticos do simcopy ('kernels/link/tests/test_amplifier.py' e 'components/link/tests/test_amplifier.py').

# %% [markdown]
# ## Referências
#
# [1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica, 4ª ed. (2014): seções 7.2, 7.4 e 7.5.
#
# [2] Notebook '4_EDFAsAndReceivers' e arquivo 'draft.py' do professor, no repositório [DigitalCoherentSystemSimulator](https://github.com/gbozelli/DigitalCoherentSystemSimulator).
