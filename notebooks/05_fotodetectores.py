# %% [markdown]
# # 05: Fotodetectores
#
# O fotodetector transforma a luz em corrente elétrica. É o fim da parte óptica do sistema: em um IMDD, depois dele só falta decidir se cada bit é 0 ou 1.
# Aqui vamos ver:
#
# - O que o detector enxerga, e o que ele perde
# - O filtro do receptor
# - O ruído de disparo e o ruído térmico
# - A BER de um sinal OOK, sem fibra
#
# Nos gráficos, a linha é a equação e os círculos são a simulação.

# %% [markdown]
# ## Modelo do fotodetector
#
# A corrente é proporcional à potência da luz [1, Eq. 4.1.1]:
#
# $$I_p = R\,P_{in}$$
#
# $R$ é a responsividade, em A/W. Usamos 1 A/W, um valor comum em 1550 nm.
# Com as duas polarizações, o ruído e o filtro do receptor, a corrente fica:
#
# $$i(t) = h(t) * \left[R\left(|A_x|^2 + |A_y|^2\right) + n(t)\right]$$
#
# com $n(t)$ o ruído e $h(t)$ a resposta do filtro.

# %%
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erfc
from simcopy.plotting import apply_style
apply_style()          # estilo das figuras: guia de figuras do TCC (src/simcopy/plotting.py)

from simcopy.components.rx.photodiode import Photodiode
from simcopy.config.components import PhotodiodeConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalGeometry, Waveform
from simcopy.core.units import Q_ELECTRON, dbm_to_w, lin_to_db, w_to_dbm
from simcopy.kernels.common.filters import apply_response, lowpass_response, noise_bandwidth
from simcopy.kernels.rx.photodiode import photocurrent, receiver_noise, thermal_density

responsivity = 1.0                                     # [A/W]

# %% [markdown]
# ## Detecção quadrática
#
# O detector responde à potência, que é o módulo do campo ao quadrado. Então ele perde a fase da luz. Mas, se há duas frequências na mesma polarização, o quadrado da soma faz aparecer a diferença entre elas (batimento):
#
# $$I(t) = R\left[P_1 + P_2 + 2\sqrt{P_1P_2}\cos(2\pi\,\Delta f\,t + \Delta\phi)\right]$$
#
# Se as duas estão em polarizações diferentes, os campos não se somam, e só sobra $R(P_1 + P_2)$.
#
# Vamos testar três casos:
#
# - Dois lasers na mesma polarização, com 1 mW e 0,5 mW, separados por 5 GHz
# - Os mesmos dois lasers, em polarizações diferentes
# - Três lasers, separados por 10 GHz, com 90° de fase entre o do meio e os dos lados (exemplo do professor [2])

# %%
grid = TimeGrid(sampling_rate=204.8e9, n_samples=2**14)
t, f = grid.time, grid.freq

def tones(*lasers):
    """Campo com vários lasers: (frequência, potência, fase, polarização)"""
    field = np.zeros((2, t.size), dtype=complex)
    for frequency, power, phase, polarization in lasers:
        field[polarization] += np.sqrt(power) * np.exp(1j * (2 * np.pi * frequency * t + phase))
    return field

cases = {
    "mesma polarização": (tones((-2.5e9, 1e-3, 0, 0), (2.5e9, 0.5e-3, 0, 0)), "blue"),
    "polarizações diferentes": (tones((-2.5e9, 1e-3, 0, 0), (2.5e9, 0.5e-3, 0, 1)), "red"),
    "três lasers": (tones((-10e9, 3e-3, np.pi/2, 0), (0, 5e-3, 0, 0), (10e9, 3e-3, np.pi/2, 0)), "green"),
}

fig, ax = plt.subplots(figsize=(8, 4))
for name, (field, color) in cases.items():
    current = photocurrent(field, responsivity)
    ax.plot(t[:100] * 1e12, current[:100] * 1e3, color=color, label=name)
    amplitude = 2 * np.abs(np.fft.fft(current)) / current.size                  # amplitude de cada frequência [A]
    values = ", ".join(f"{target/1e9:.0f} GHz = {amplitude[np.argmin(np.abs(f - target))]*1e3:.2f} mA"
                       for target in (5e9, 10e9, 20e9))
    print(f"{name}: média = {current.mean()*1e3:.2f} mA, {values}")
ax.set(ylim=(-0.5, 23), xlabel="t [ps]", ylabel="corrente [mA]", title="corrente do fotodetector")
ax.legend(loc="upper center", ncols=3)
plt.tight_layout()
plt.show()

# %% [markdown]
# Nos dois primeiros casos a potência média é a mesma, 1,5 mW. Na mesma polarização, aparece o batimento em 5 GHz, com $2\sqrt{P_1P_2}$ = 1,41 mA. Em polarizações diferentes, a corrente é constante. Por isso, no receptor coerente, o oscilador local precisa estar na mesma polarização do sinal.
# Com três lasers, deveria haver um batimento em 10 GHz entre o do meio e cada um dos lados. Com essa fase, os dois se cancelam, e só sobra o de 20 GHz, entre os dos lados. A corrente depende da fase entre as frequências, e não só da potência de cada uma. É o que a dispersão da fibra muda.

# %% [markdown]
# ## Filtro do receptor
#
# O receptor não responde a todas as frequências. Se a banda for muito pequena, os bits se misturam. Se for muito grande, entra ruído demais.
# O caso mais simples é um circuito RC. Para uma entrada que sobe de uma vez, ele demora um tempo $T_r$ para ir de 10% a 90% [1, Eq. 4.1.7 a 4.1.9]:
#
# $$T_r = \frac{\ln 9}{2\pi B} \approx \frac{0{,}35}{B}$$
#
# No simcopy, usamos um filtro de Bessel de ordem 4. Ele atrasa todas as frequências do sinal quase do mesmo jeito, então o formato do pulso é mantido.
# Vamos comparar os dois, com a mesma banda de 10 GHz.

# %%
grid = TimeGrid(sampling_rate=400e9, n_samples=2**16)
t, f = grid.time, grid.freq
bandwidth = 10e9
f_axis = np.linspace(0.1e9, 40e9, 400)
start = 1e-9
step = (t >= start).astype(float)

fig, ax = plt.subplot_mosaic("AB;CC", figsize=(10, 7.6))
ax = list(ax.values())
for name, order, color in [("RC", 1, "red"), ("Bessel de ordem 4", 4, "blue")]:
    response = lowpass_response(f_axis, bandwidth, "bessel", order)
    delay = -np.gradient(np.unwrap(np.angle(response)), 2 * np.pi * f_axis)
    output = apply_response(step, lowpass_response(f, bandwidth, "bessel", order))
    after = slice(np.argmax(step), None)               # a FFT é circular: só olhamos depois da subida
    rise = (np.argmax(output[after] > 0.9) - np.argmax(output[after] > 0.1)) * grid.dt
    noise_band = noise_bandwidth(lowpass_response(f, bandwidth, "bessel", order), f)
    ax[0].plot(f_axis * 1e-9, 20 * np.log10(np.abs(response)), color=color, label=name)
    ax[1].plot(f_axis * 1e-9, delay * 1e12, color=color, label=name)
    ax[2].plot((t - start) * 1e12, output, color=color, label=name)
    print(f"{name}: tempo de subida = {rise*1e12:.0f} ps, banda de ruído = {noise_band*1e-9:.1f} GHz")
print(f"equação do RC: tempo de subida = {np.log(9)/(2*np.pi*bandwidth)*1e12:.0f} ps")
ax[0].axhline(-3, color="gray", lw=1)
ax[0].set(ylim=(-40, 3), xlabel="f [GHz]", ylabel="resposta [dB]", title="(a) resposta em frequência")
ax[1].set(xlabel="f [GHz]", ylabel="atraso [ps]", title="(b) atraso de cada frequência")
ax[2].set(xlim=(-20, 150), xlabel="t [ps]", ylabel="saída [u.a.]", title="(c) saída para uma subida")
for a in ax:
    a.legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# Os dois sobem no mesmo tempo, mas o RC deixa passar muito mais ruído: a resposta dele cai devagar, e o que está acima de 10 GHz ainda passa.
# A banda de ruído é a banda que um filtro quadrado precisaria ter para deixar passar o mesmo ruído. É ela que entra nas contas da próxima seção, e não a de 3 dB.

# %% [markdown]
# ## Ruído de disparo e ruído térmico
#
# O receptor tem duas fontes de ruído:
#
# - Ruído de disparo: os elétrons saem um a um, em instantes aleatórios. Quanto mais corrente, mais ruído
# - Ruído térmico: os elétrons do circuito se agitam com a temperatura, mesmo sem luz
#
# As variâncias da corrente são [1, Eq. 4.4.5 e 4.4.9]:
#
# $$\sigma_s^2 = 2q\,I_p\,\Delta f,\qquad \sigma_T^2 = i_n^2\,\Delta f$$
#
# com $\Delta f$ a banda de ruído, e $i_n$ a densidade do ruído térmico. Vamos usar 10 pA/√Hz, o valor do cenário do VPI. As duas variâncias se somam, e a SNR é [1, Eq. 4.4.12]:
#
# $$\mathrm{SNR} = \frac{(R\,P_{in})^2}{\sigma_s^2 + \sigma_T^2}$$

# %%
thermal = 10e-12                                       # [A/√Hz]
response = lowpass_response(f, bandwidth, "bessel", 4)
noise_band = noise_bandwidth(response, f)
p_axis, p_points = np.linspace(-40, 10, 100), np.array([-40, -30, -20, -10, 0, 10])
shot_eq = 2 * Q_ELECTRON * responsivity * dbm_to_w(p_axis) * noise_band
thermal_eq = np.full(p_axis.size, thermal**2 * noise_band)

rng = np.random.default_rng(0)
shot_sim, thermal_sim = [], []
for p in p_points:
    current = np.full(f.size, responsivity * dbm_to_w(p))
    shot_sim.append(np.var(apply_response(receiver_noise(current, grid.sampling_rate, rng, thermal=0.0, shot=True), response)))
    thermal_sim.append(np.var(apply_response(
        receiver_noise(current, grid.sampling_rate, rng, thermal=thermal, shot=False), response)))
shot_sim, thermal_sim = np.array(shot_sim), np.array(thermal_sim)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].semilogy(p_axis, shot_eq, color="blue", label="disparo")
ax[0].semilogy(p_points, shot_sim, "o", mfc="none", color="blue")
ax[0].semilogy(p_axis, thermal_eq, color="red", label="térmico")
ax[0].semilogy(p_points, thermal_sim, "o", mfc="none", color="red")
signal = (responsivity * dbm_to_w(p_axis))**2
ax[1].plot(p_axis, lin_to_db(signal / shot_eq), "--", color="blue", label="só disparo")
ax[1].plot(p_axis, lin_to_db(signal / thermal_eq), "--", color="red", label="só térmico")
ax[1].plot(p_axis, lin_to_db(signal / (shot_eq + thermal_eq)), color="black", label="os dois")
ax[1].plot(p_points, lin_to_db((responsivity * dbm_to_w(p_points))**2 / (shot_sim + thermal_sim)), "o",
           mfc="none", color="black")
ax[0].set(xlabel="$P_{in}$ [dBm]", ylabel="variância [A²]", title="(a) variância dos ruídos")
ax[1].set(xlabel="$P_{in}$ [dBm]", ylabel="SNR [dB]", title="(b) SNR do receptor")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

print(f"os dois ruídos são iguais em {w_to_dbm(thermal**2 / (2 * Q_ELECTRON * responsivity)):.1f} dBm")
print(f"maior diferença para as equações: {100*max(np.max(np.abs(shot_sim / (2*Q_ELECTRON*responsivity*dbm_to_w(p_points)*noise_band) - 1)), np.max(np.abs(thermal_sim / thermal_eq[0] - 1))):.0f}%")
print(f"resistor de 50 ohms a 300 K: {thermal_density(300, 50)*1e12:.0f} pA/√Hz")

# %% [markdown]
# O ruído térmico é o mesmo em qualquer potência, e o de disparo cresce com ela. Eles são iguais em −5 dBm. Em um receptor comum a potência é menor que isso, então quem limita é o ruído térmico.
# Nessa região, cada dB a mais de potência melhora a SNR em 2 dB. Quando o ruído de disparo domina, cada dB melhora só 1 dB.
# A diferença de alguns por cento para as equações é estatística, pois a janela simulada é curta.

# %% [markdown]
# ## BER de um sinal OOK
#
# Agora dá pra montar o primeiro sistema completo, sem fibra: bits, luz, fotodetector, filtro e decisão.
# Na decisão, comparamos a corrente de cada bit com um limiar $I_D$. O ruído às vezes faz um 0 passar do limiar, ou um 1 ficar abaixo dele, e isso é um erro. A BER é a fração de bits errados. Se o ruído é gaussiano, ela sai do fator Q [1, Eq. 4.6.8 a 4.6.11]:
#
# $$Q = \frac{I_1 - I_0}{\sigma_1 + \sigma_0},\qquad \mathrm{BER} = \tfrac{1}{2}\,\mathrm{erfc}\!\left(\frac{Q}{\sqrt{2}}\right),\qquad
# I_D = \frac{\sigma_0 I_1 + \sigma_1 I_0}{\sigma_0 + \sigma_1}$$
#
# com $I_1$, $I_0$, $\sigma_1$ e $\sigma_0$ a média e o desvio padrão da corrente nos bits 1 e 0.
#
# Vamos enviar 200 mil bits a 10 Gb/s, contar os erros, e comparar com a fórmula. O receptor é o bloco `Photodiode` do simcopy, que junta o detector, os dois ruídos e o filtro de Bessel, aqui com banda de 7,5 GHz.

# %%
bit_rate, sps, n_bits = 10e9, 16, 200_000
grid = TimeGrid(sampling_rate=bit_rate * sps, n_samples=n_bits * sps)
bits = np.random.default_rng(1).integers(0, 2, n_bits)
geometry = SignalGeometry(n_symbols=n_bits, bits_per_symbol=1, samples_per_symbol=sps, n_pol=1)
# luz ligada nos bits 1, com subidas e descidas suaves
pulses = apply_response(np.repeat(bits.astype(float), sps), lowpass_response(grid.freq, 2 * bit_rate, "bessel", 4))
receiver = Photodiode(PhotodiodeConfig(responsivity=responsivity, thermal_noise_density=thermal, bandwidth_factor=0.75),
                      symbol_rate=bit_rate, id="rx.photodiode")

def receive(average_power, seed):
    """Corrente do receptor para uma potência média [W]"""
    field = np.sqrt(2 * average_power * np.clip(pulses, 0, None)).astype(complex)[None, :]
    x = Waveform(samples=field, grid=grid, domain=Domain.OPTICAL, geometry=geometry, channel_id=0)
    return receiver(x, SimContext(grid=grid, root_seed=seed)).samples[0].real

def decide(current):
    """Melhor instante de decisão dentro do bit, fator Q e BER contada"""
    best = (0, 0, 0)
    for k in range(sps):
        samples = current[k::sps]
        ones, zeros = samples[bits == 1], samples[bits == 0]
        s1, s0 = ones.std(), zeros.std()
        q = (ones.mean() - zeros.mean()) / (s1 + s0)
        if q > best[0]:
            best = (q, k, (s0 * ones.mean() + s1 * zeros.mean()) / (s0 + s1))
    q, k, threshold = best
    return q, np.mean((current[k::sps] > threshold) != (bits == 1)), k

powers = np.array([-28, -27, -26, -25, -24.5])         # [dBm]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
q_values, counted = [], []
for k, p in enumerate(powers):
    current = receive(dbm_to_w(p), seed=10 + k)
    q, ber, instant = decide(current)
    q_values.append(q)
    counted.append(ber)
    print(f"{p:.1f} dBm: Q = {q:.2f}, {ber*n_bits:.0f} erros, BER contada = {ber:.1e}, "
          f"pela fórmula = {0.5*erfc(q/np.sqrt(2)):.1e}")
    if p == -25:                                       # diagrama de olho
        for b in range(10, 310):
            piece = slice(b * sps + instant - sps, b * sps + instant + sps + 1)
            ax[0].plot(np.linspace(-1, 1, 2 * sps + 1), current[piece] * 1e6, color="blue", lw=0.4, alpha=0.4)

q_axis = np.linspace(1.5, 4.2, 100)
ax[1].semilogy(q_axis, 0.5 * erfc(q_axis / np.sqrt(2)), color="blue", label="equação")
ax[1].semilogy(q_values, counted, "o", mfc="none", color="red", label="erros contados")
ax[0].set(xlabel="tempo [bits]", ylabel="corrente [µA]", title="(a) diagrama de olho em −25 dBm")
ax[1].set(xlabel="Q", ylabel="BER", title="(b) BER pelo fator Q")
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# A BER contada segue a fórmula de perto. Com mais potência, sobram poucos erros para contar, e a diferença aumenta: com 12 erros, por exemplo, a incerteza é de uns 30%.
# É por isso que o fator Q é útil. Uma BER de $10^{-9}$ precisa de Q = 6, e para contar esses erros seriam necessários mais de $10^{10}$ bits. Pela fórmula, bastam algumas centenas.
# No próximo sistema (notebook 07), entram o transmissor e a fibra.
#
# As mesmas comparações estão nos testes automáticos do simcopy ('kernels/rx/tests/test_photodiode.py', 'kernels/common/tests/test_filters.py' e 'components/rx/tests/test_photodiode.py').

# %% [markdown]
# ## Referências
#
# [1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica, 4ª ed. (2014): seções 4.1, 4.4 e 4.6.
#
# [2] Notebook '4_EDFAsAndReceivers' do professor, no repositório [DigitalCoherentSystemSimulator](https://github.com/gbozelli/DigitalCoherentSystemSimulator).
