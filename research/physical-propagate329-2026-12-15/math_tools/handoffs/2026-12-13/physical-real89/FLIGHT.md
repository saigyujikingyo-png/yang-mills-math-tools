# 单步推前的准入条件

[RESTART](RESTART.md) 的中间层试验需要下面这个命题。记 `R` 为原 `Roost.Factor`。对真实 `Chord` \(W\) 和**每个** `Y : Chord.Flight A N m p`，
\[
       (W.\mathrm{moment}\ Y).\mathrm{eval}
       =(\mathrm{clock.op}\ m\ p).\mathrm{push}\,
                    Y.\mathrm{val}.\beta\;Y.\mathrm{val}.\mathrm{eval}.
                                                                    \tag{F1}
\]
这里仅断言逐点等式。试验无须、也没有被证明满足原 `PeriodFuture`。

**量词区别。** `FullVolume/C/Paint.lean` 的 `spatial A` 将 `A.B.bake.retain` 换成恒真。`Pass.register` 与 `Chord.Flight` 用这一版 `Lives`。原 `Chord.spores`、`Spring.moves` 和 `Lyrics.supplier` 用未作替换的 `Lives A.B.bake`，后者经 `Machine.ready` 和 `recipe` 包括从真顶层来的 `PeriodFuture`。故不能仅凭常值曲线直接对试验调用这三个引理。下面取单步计算中**先于**这项历史登记的逐场恒等式。所用原文见 [SOURCES §2](SOURCES.md)。

## 1　固定原输入、付款及布局

写 \(U=Y.\mathrm{val}\)，\(s=[0,0]\)，\(Q(x)\equiv U\)，\(\alpha=A.B.\mathrm{kin}.\mathrm{alpha}\ N\ m\)，\(P=A.B.a.\mathrm{budget}\ m\)。按 `FullVolume/Orbit/Stardust.lean` 的 `Apse.gloss` 证明头几行做以下选择。

* `Rain.unchanged` 给常曲线条件，\(Y\) 的两项条件正是 `verdict` 所需的 `Lives (spatial A).bake` 及带条件。取它给出的 `Embrasure` \(H\)。记 \(I=H.\mathrm{base}\)，\(L=H.\mathrm{sister}(H.\mathrm{latch}\,0)\)。因为 \(s\) 是单点，两个 `houses` 在此重合。取原 \(d=W.\mathrm{order}(\mathrm{listIn}\ U)\)，原 `W.tone`。`W.city` 的 `emits` 在 0 给 `uptick H d 0` 的 `Meadow.Budget` 和 `beams` 的逐点预算。
* `W.at_turn`（`FullVolume/C/Ribbon.lean`）把 \(W.\mathrm{listing}\ Y,\ W.\mathrm{source}\ Y,\ W.\mathrm{moment}\ Y\) 分别精确对齐到 `Rain.opening H`、`Rain.charmT H he W.tone d 0` 及相应的 `Return.result`。它与 `verdict` 用同一版 `Lives`。以下所有计算均取这些数据，没有更换退役序号、相位或一步映射。

## 2　先取得完整的场密度，再重组

令 \(S=\mathrm{clock.op}\ m\ p\)，\(O\) 为相应 `Forest`，\(\chi=\mathrm{Chi.canonical}\)。`Rain.masts` 的证明末行对本 \(H,L\) 使用 `Boulevard.lays`，取其第一投影给
`Collection.Local (posting P I) P (H.fullSong 0)`。**同一次调用的第二投影**由 `Song.forward` 给出，对每个 \(V\)
\[
 S.\mathrm{push}\,U.\beta\ U.\mathrm{eval}\ V
     =\mathrm{earlyValue}(\mathrm{posting}\ P\ I,\ldots,
                  H.\mathrm{fullSong}\,0,U.\beta,H.\mathrm{payment}\ O\ 0,\alpha)(V).
                                                                    \tag{F2}
\]
此处 `Pane.panel` 取 `(A.B.a.S.oneStep m p).exact_size`，故就是 \(S\)，由 `UVNext/PRICED_KERNELS/Tori.lean` 里 `again` 后的示例逐定义相等。`Pane.orchestra` 给同一向下路径、同一 `clip`。第一、第二投影均只依赖 `masts` 已提供的条件。

对 (F2) 右侧直接用 `Marlin.carries`。其参数按 `Rain/Glazing.lean` 的 `sprint` 最后三行所列，但改用下述对 `spatial` 也有效的输入。

1. \(C=H.\mathrm{doors}\)，\(T=\mathrm{uptick}\ H\ d\ 0\)，\(g=\mathrm{beams}\)，\(t=\mathrm{nights}\)。\(R_{\rm post}=\mathrm{posting}\ P\ I,\ F=H.\mathrm{fullSong}\,0\)。两套的 `hard`、`hardRead` 逐定义相同，均为 `Refrain.reserve` 及同一 `fuse` 读数。对称性分别由 `Song.motion` 与 `Beam.moves` 给出。
2. \(T\) 的 `Meadow.Budget` 即第 1 节的 `W.city` 支出。`Ingredients` 用 `FullVolume/C/Brawn.lean` 的 `Rain.lavish`，所需 `Lives` 明写为 `(spatial A).bake`。当中取 `R.pledging`、`R.inn`、`R.settles`，与 `Apse.gloss` 相同。
3. 所需的 `additive` 逐场等式就是 `Trio.levy`，使用 `Rain.masts` 那一份 `Collection.Local`，取 `W.tone.offers d (Rain.minute H he 0)`。按 `FullVolume/C/Bakers.lean`，`ornament`、`insight` 正是此处的 \(g,t\)。常数是 \(u=\mathrm{Meadow.barony}(I,\chi,d,\alpha,0,1)\)。

于是 (F2) 的右侧等于 `opening`、`charmT` 上的 `earlyValue`，其标量为 \(\tau=H.\mathrm{payment}\ O\ 0-u\)。这是所有 \(V\) 上的等式，包含带旗场。由第 1 节可把这两个数据分别换回 `W.listing Y`、`W.source Y`。过程中既不要求 `Return.atlas`，也未删去有符号气体。

## 3　完成复位

在常曲线及 \(s\) 上取 `Roof.coating` 取得 `Return.Prices`，其输入仅需带条件。`Apse.gloss` 给实际 `listing` 与 `source` 的 `Collection.Local`，价格即同一 `forecastE`、`forecastK`。对这些数据，`UVNext.CouplingReset.target Q 0` 正是 (F2) 左侧。由第 2 节，`AnalyticBridge/VERIFIED_RESET_STEP/Payment.lean` 的 `Return.settled` 所需 `he` 已有，若取常值 `source`、\(\tau\) 也同样成立。`settled` 给 `trial` 的 `eval = target` 和 `scalar target = vac` 两式。按 `Template.install` 和 `Return.result` 定义代入后就是 (F1)。这一步没有使用 `Return.Honors`、`Move.step`、`Move.bundle.loads` 中的历史条件。

因此可将任一合格正初值送入同一原核，按 `Apse.savory` 取得下一层的 `spatial` 有效表示。还需独立核实下层输入的温度带和范数，才可继续。[RESTART (C5)–(C6)](RESTART.md) 与 [BOX (C13)](BOX.md) 分别完成第一、第二盒的这两项核实。
