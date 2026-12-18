# 在原单步映射上给出较宽的实直线

本文区分两个输入。一项是[导数稿 (F9)](../physical-firstaudit104/README.md) 的原盘模界，另一项是该稿 §4.1–2 已调用的十月单步曲线。前者单用有 [README §4](README.md) 的反例。后者本身足以得到八阶。以下保持所有原映射及其实际裸值。文件相对十月快照的 `YM`，提交号 `3456e5e75cf8d4cd558955a5c7638fba2d68f464`。

## 1　只在输入中放大一个实方向

在输入参考强度 \(x\) 处，写
\[
 h=x^{-1/32},\quad p=x^{1/256},\quad q_0=x^{-1/128},
 \quad w=x^{-3/256}/256,\quad d=w/h .
\]
原来的 `fromLambda` 仍为 \(x(hy)^2\)。考察以 \(y\) 为中心的图，用 \((y+d z,a+v)\) 读取强度与活动，第二坐标用原范数。对实中心 \(17/20\le hy\le23/20\)，\(|z|\le2\)，令 \(s=h(y+dz)\)。由 \(w\le1/256\)，
\(33/40\le s\le47/40\)。取 \(|u|\le1\)，原坐标的直线为 \(y+d(z+\theta u)\)。它的强度是
\[
 x(s+\theta w u)^2=x l^2(a_0+a_1\theta)^2,\qquad
 l=s-6p w,\quad a_0=s/l,\quad a_1=w u/l .
\]
因 \(p w=q_0/256\)，有
\[
 l\ge3/4,\qquad s+6p w\le4/3,\qquad
 1\le a_0-6p|a_1|\le a_0+6p|a_1|
     \le1+\frac{12p w}{l}\le1+q_0 .
\]
因此在全段 \(|\theta|\le6p\) 强度都在 \([x/2,2x]\)，且 \(x l^2\) 本身也在带内。这些正是 [Ray/Veer 第 12–18 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Ray/Veer.lean#L12-L18) 的原 Fold。段外取 \(x l^2\)，得到原 Bell 及 Mist 所需的整条函数。这里 \(p,q_0\) 仍是原 fire、thaw。上面直接构造所需曲线，避免把原 `priced` 的 \(|u|\le1\) 误用于 \(|du|>1\)。

## 2　原预算给出新的系数束

在每一层固定同一输入队伍、输出队伍和原 moment。对输入读数 \(a+\theta v\) 取 \(|\theta|\le1\) 且全段活动范数至多一。按 `FullVolume/Table/Vola` 的 register、teacher 得真 Director。其四条 SectorOn 条件见 `FullVolume/Sym/Chill` 第 49–53 行。第一条用上节强度，第二条是同一布局的 prier，另两条来自固定掩膜上的仿射活动值，按 `Table/Mirth.tours` 的证明，在不健康处的正则值也恒零。故可直接用 [Table/Vola.stamped](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Table/Vola.lean#L75-L89) 得到中心附近每条直线上原大小的 Rebar，活动半径 \(q/2\)、复位增量半径 \(q\)，这里 \(q\) 是原 choir 的常数。实读数与实际输出相同，由原 `Aces.espy` 逐点应用于 \(y+d(z+\theta u)\)，只需该点在 emcee 内。在 `Gain/Rate.incomeP` 使用的区间上 \(|z|\le1/8,\ |u|\le1/4\)，故该条件成立。

顶层取上述 Bell，直接用 `Table/Whiz.instruct` 自取得 Bell 后的推导。其 Tent.columns 对任意该型 Bell 有效，\(q/2\le p\)，所得 Rebar 仍为同一价格。保留原 `Gain/Rate.roundTrip,exitP`，分别作用于上述实函数 \((z,v)\mapsto\text{原读数}(y+d z,a+v)\) 及顶层的一元实函数。邻域、方向和模界与 incomeP、bootP 证明中的相同，实变量线性空间未变。于是 \(1/4\) 球上的 Pulse 价格分别仍为 glint 和 \(2f_i\)，无需再乘 \(d\)。改动仅在证明曲线准入之前，未对已经得到的 Pulse 作半径外代入。

对实际强度差 \(Q_i\)，局部标量变量恰是
\[
 z_i=w_i^{-1}\left(\sqrt{\beta'_i/x_i+Q_i/x_i}-\sqrt{\beta'_i/x_i}\right),
 \qquad w_i=x_i^{-3/256}/256.
\]
所以 \(\|z_i\|\le2\|Q_i\|/(x_iw_i)\)。设 \(R=c_0 H^{1-\nu},\ \nu=3/256\)，取 \(c_0\) 足够小。按[原 OFFSET §2](../../2026-12-13/physical-infra90/OFFSET.md) 的系数绝对和归纳，\(\|Q_i\|\le2c_G R\)，活动差束不超过 \(c_G R/(x_iw_i)\)。用 \(x_{i+1}-x_i\ge c_G\log3\) 和 \(f_i\lesssim x_i^{-1/10}\)，
\[
 \sum_{i\ge m}\frac{f_i}{x_{i+1}w_{i+1}}
 \lesssim H^{-1/10+\nu}.
\]
这给 (F9)–(F10) 且保留 (F8)。在实邻近点的识别用 Hits.jingle，复盘只读系数。没有更改原时钟的 `Search`、shooting 或 Competes，也无需为更宽的轨道重验全程标量预算。以上属对原单步前提的纸面推论，仍依赖导数稿 §4.1 共同布局和原 Purch 的转移。

最小幂次余量 \(1/10-8\nu=1/160\)。若把 \(3/256\) 换成更小的固定幂，\(p w/q_0\) 无界，这里所用同一份 Fold 不能支持该改变。
