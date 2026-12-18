# %% [markdown]
# # 06: Multiplexador e demultiplexador
#
# Uma fibra consegue levar vários canais ao mesmo tempo, desde que cada um esteja em uma frequência diferente. É o WDM. O multiplexador (mux) junta os canais antes da fibra, e o demultiplexador (demux) separa cada um no receptor.
# Aqui vamos ver:
#
# - Como quatro canais ficam no espectro
# - Os filtros do demux
# - Se o canal volta igual depois do mux e do demux
# - Quanto vaza dos canais vizinhos
#
# Nos gráficos, a linha é a equação e os círculos são a simulação.

# %% [markdown]
# ## Juntando os canais
#
# No simcopy, cada transmissor trabalha com o seu canal centrado em zero. O mux leva cada canal para a frequência dele, e soma os campos:
#
# $$A(t) = \sum_k A_k(t)\,e^{-i2\pi f_k t}$$
#
# O sinal de menos é a convenção do notebook 01: frequência positiva é mais azul.
#
# Vamos usar quatro canais QPSK de 50 GBd e 1 mW, separados por 75 GHz. Os pulsos têm a forma da raiz do cosseno levantado, com fator de roll-off de 0,2. Então cada canal ocupa $(1 + 0{,}2) \cdot 50 = 60$ GHz, e sobram 15 GHz livres entre um canal e outro.

# %%
import numpy as np
import matplotlib.pyplot as plt
from simcopy.plotting import apply_style
apply_style()          # estilo das figuras: guia de figuras do TCC (src/simcopy/plotting.py)

from simcopy.components.link.wdm import Demultiplexer, Multiplexer
from simcopy.config.components import OpticalFilterConfig
from simcopy.core.context import SimContext
from simcopy.core.grid import TimeGrid
from simcopy.core.signals import Domain, SignalGeometry, Waveform
from simcopy.kernels.tx.pulse_shaping import root_raised_cosine_response
from simcopy.kernels.link.wdm import apply_optical_filter, bandpass_response, frequency_shift

symbol_rate, rolloff, spacing = 50e9, 0.2, 75e9
power = 1e-3                                           # de cada canal [W]
n_symbols, sps = 2**12, 12
grid = TimeGrid(sampling_rate=symbol_rate * sps, n_samples=n_symbols * sps)
n = grid.n_samples
f = grid.optical_frequency                             # positivo = azul
offsets = spacing * (np.arange(4) - 1.5)               # posição de cada canal [Hz]
geometry = SignalGeometry(n_symbols=n_symbols, bits_per_symbol=2, samples_per_symbol=sps, n_pol=1)

def qpsk_channel(seed):
    """Canal QPSK de 1 mW, na polarização X"""
    rng = np.random.default_rng(seed)
    symbols = rng.choice([-1, 1], n_symbols) + 1j * rng.choice([-1, 1], n_symbols)
    impulses = np.zeros(n, dtype=complex)
    impulses[::sps] = symbols
    x = np.fft.ifft(np.fft.fft(impulses) * root_raised_cosine_response(f, symbol_rate, rolloff))
    field = np.zeros((2, n), dtype=complex)
    field[0] = x * np.sqrt(power / np.mean(np.abs(x)**2))
    return field

def waveform(field, k):
    return Waveform(samples=field, grid=grid, domain=Domain.OPTICAL, geometry=geometry, reference_offset=offsets[k], channel_id=k)

channels = [qpsk_channel(seed) for seed in range(4)]
ctx = SimContext(grid=grid, root_seed=1)
mux = Multiplexer(offsets=tuple(offsets))
combined = mux([waveform(c, k) for k, c in enumerate(channels)], ctx)
print("posição dos canais:", offsets * 1e-9, "GHz")
print(f"potência total: {combined.power*1e3:.3f} mW")

# %% [markdown]
# A potência total é a soma das quatro, porque os canais não se sobrepõem no espectro.

# %% [markdown]
# ## Filtros do demux
#
# O demux é um filtro óptico centrado no canal que queremos. Vamos comparar três:
#
# - Retangular, de 75 GHz: passa tudo dentro da banda, e nada fora. É o do código do professor [2]
# - Gaussiano, de 70 GHz: corta aos poucos
# - Supergaussiano de ordem 3, de 70 GHz: também corta aos poucos, mas é mais plano no meio e mais rápido nas bordas
#
# O gaussiano e o supergaussiano têm a mesma fórmula, e só muda a ordem $m$:
#
# $$|H(f)|^2 = \exp\!\left[-\ln 2\left(\frac{2(f - f_k)}{B}\right)^{2m}\right]$$
#
# Com qualquer ordem, metade da potência passa nas bordas da banda $B$.

# %%
filters = {"retangular": (OpticalFilterConfig(75e9, "rectangular"), "red"),
           "supergaussiano": (OpticalFilterConfig(70e9, "supergaussian", 3), "blue"),
           "gaussiano": (OpticalFilterConfig(70e9, "supergaussian", 1), "green")}

def response(config, center):
    return bandpass_response(f, center, config.bandwidth, config.filter_type, config.filter_order or 1)

order = np.argsort(f)
spectrum = np.sum(np.abs(np.fft.fft(combined.samples, axis=1))**2, axis=0)[order]
spectrum = np.convolve(spectrum, np.ones(32) / 32, mode="same")            # média, para ficar menos ruidoso
center = n // 2
time = (np.arange(n) - center) * grid.dt

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
ax[0].fill_between(f[order] * 1e-9, 10 * np.log10(spectrum / spectrum.max() + 1e-30), -60, color="0.85",
                   label="canais")
for name, (config, color) in filters.items():
    ax[0].plot(f[order] * 1e-9, 20 * np.log10(response(config, offsets[1])[order] + 1e-30), color=color, label=name)
    impulse = np.abs(np.fft.fftshift(np.fft.ifft(response(config, 0.0))))
    ax[1].semilogy(time * 1e12, impulse / impulse.max(), color=color, label=name)
ax[0].set(xlim=(-160, 160), ylim=(-50, 18), xlabel="f [GHz]", ylabel="[dB]", title="(a) canais e filtros no canal 2")
ax[1].set(xlim=(-80, 80), ylim=(1e-4, 100), xlabel="t [ps]", ylabel="resposta [u.a.]", title="(b) resposta ao impulso")
ax[0].legend(loc="upper center", ncols=2)
ax[1].legend(loc="upper center", ncols=2)
plt.tight_layout()
plt.show()

# %% [markdown]
# No espectro, o retangular parece perfeito. O problema está no tempo (b): um corte brusco na frequência faz a resposta oscilar por muito tempo. Se uma parte do sinal ficar na borda do filtro, um símbolo passa a interferir em outros bem distantes. Além disso, um filtro assim não existe na prática.
# O gaussiano não oscila, mas corta as bordas do próprio canal e deixa passar parte dos vizinhos. O supergaussiano fica no meio dos dois.

# %% [markdown]
# ## O canal volta igual?
#
# Agora juntamos os quatro canais, separamos o canal 2, e comparamos com o que foi transmitido. Repetimos também com o canal 2 sozinho, para saber se o erro vem dos vizinhos ou do próprio filtro.

# %%
k = 1                                                  # canal 2
alone = mux([waveform(c if i == k else 0 * c, i) for i, c in enumerate(channels)], ctx)

def receive(x, config):
    """Demux no canal 2, de volta para o centro do espectro"""
    output = Demultiplexer(config, center=offsets[k], channel_id=k)(x, ctx)
    return frequency_shift(output.samples, -offsets[k], grid.time)

def relative_error(field):
    """Potência do erro / potência do canal"""
    return np.sum(np.abs(field - channels[k])**2) / np.sum(np.abs(channels[k])**2)

fig, ax = plt.subplots(figsize=(10, 4))
piece = slice(0, 180)
ax.plot(grid.time[piece] * 1e12, channels[k][0, piece].real / np.sqrt(power), color="black", lw=3, alpha=0.35,
        label="transmitido")
for name, (config, color) in filters.items():
    received = receive(combined, config)
    ax.plot(grid.time[piece] * 1e12, received[0, piece].real / np.sqrt(power), "--" if name == "retangular" else "-",
            color=color, label=name)
    print(f"{name}: erro com os quatro canais = {relative_error(received):.1e}, "
          f"só com o canal 2 = {relative_error(receive(alone, config)):.1e}")
ax.set(ylim=(-2, 2.8), xlabel="t [ps]", ylabel="campo / $\\sqrt{P}$", title="canal 2 depois do demux (parte real)")
ax.legend(loc="upper center", ncols=4)
plt.tight_layout()
plt.show()

# %% [markdown]
# Com o filtro retangular, o canal volta igual, e a diferença é só o arredondamento do computador. Isso acontece porque cada canal ocupa 60 GHz e cabe inteiro nos 75 GHz do filtro, sem encostar nos vizinhos.
# Com o supergaussiano, o erro é menor que 0,1% da potência do canal. Uma parte vem do próprio filtro, que atenua um pouco as bordas do canal, e o resto vem dos vizinhos.
# Com o gaussiano, o erro é de 14%. Com o canal sozinho ele é só 0,6%, então quase tudo vem dos vizinhos.

# %% [markdown]
# ## Vazamento dos vizinhos
#
# A potência que vaza dos canais vizinhos para o canal $m$ é a parte do espectro deles que passa pelo filtro. Dividindo pela potência do canal, temos $X$ [1, Eq. 6.3.1]. Para compensar essa interferência, o canal precisaria de um pouco mais de potência, que é a penalidade [1, Eq. 6.3.4]:
#
# $$X = \frac{1}{P_m}\sum_{n\neq m}\int |H(f)|^2\,S_n(f)\,df, \qquad \delta = 10\log_{10}(1 + X)$$
#
# Para medir, desligamos o canal 2, e vemos quanta potência ainda sai do demux dele.

# %%
neighbors = mux([waveform(c if i != k else 0 * c, i) for i, c in enumerate(channels)], ctx)
# espectro médio de um canal: o quadrado da raiz do cosseno levantado
def expected_leak(config):
    total = 0.0
    for i in range(4):
        if i != k:
            shape = root_raised_cosine_response(f - offsets[i], symbol_rate, rolloff)**2
            total += np.sum(np.abs(response(config, offsets[k]))**2 * shape) / np.sum(shape)
    return total

def measured_leak(config):
    output = Demultiplexer(config, center=offsets[k], channel_id=k)(neighbors, ctx)
    return output.power / power

bands = np.linspace(40e9, 110e9, 71)
points = np.linspace(40e9, 110e9, 8)
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for name, (config, color) in filters.items():
    def with_band(b):
        return OpticalFilterConfig(b, config.filter_type, config.filter_order)
    expected = np.array([expected_leak(with_band(b)) for b in bands])
    measured = np.array([measured_leak(with_band(b)) for b in points])
    ax[0].semilogy(bands * 1e-9, expected + 1e-20, color=color, label=name)
    ax[0].semilogy(points * 1e-9, measured + 1e-20, "o", mfc="none", color=color)
    ax[1].plot(bands * 1e-9, 10 * np.log10(1 + expected), color=color, label=name)
    x = measured_leak(config)
    print(f"{name}, {config.bandwidth*1e-9:.0f} GHz: vazamento = {x:.1e}, equação = {expected_leak(config):.1e}, "
          f"penalidade = {10*np.log10(1 + x):.3f} dB")
ax[0].set(ylim=(1e-8, 1e3), xlabel="banda do filtro [GHz]", ylabel="X", title="(a) potência que vaza dos vizinhos")
ax[1].set(xlabel="banda do filtro [GHz]", ylabel="penalidade [dB]", title="(b) penalidade")
ax[0].legend(loc="upper left")
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# O filtro retangular não deixa vazar nada até 90 GHz. Os vizinhos começam a 45 GHz do centro do canal (75 − 30), e só depois disso a borda do filtro chega neles.
# Com 70 GHz, o supergaussiano deixa passar 0,04% da potência, e a penalidade é desprezível. O gaussiano deixa passar 14%, e a penalidade é de 0,56 dB.
# Diminuir a banda reduz o vazamento, mas também corta o próprio canal. Então o melhor filtro é o que é plano no meio e cai rápido nas bordas, e por isso usamos o supergaussiano de ordem 3 nos sistemas com vários canais.
#
# As mesmas comparações estão nos testes automáticos do simcopy ('kernels/link/tests/test_wdm.py' e 'components/link/tests/test_wdm.py').

# %% [markdown]
# ## Referências
#
# [1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica, 4ª ed. (2014): seções 6.2.2 e 6.3.1.
#
# [2] Arquivo 'draft.py' do professor, no repositório [DigitalCoherentSystemSimulator](https://github.com/gbozelli/DigitalCoherentSystemSimulator).
