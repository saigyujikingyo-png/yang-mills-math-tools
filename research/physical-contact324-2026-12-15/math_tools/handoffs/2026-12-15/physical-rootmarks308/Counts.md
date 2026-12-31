# 同一大整数有指数多份，三维全零也有指数多份

沿 [CH1–2](Chirp.md) 的原下穿及限序。以下两条论证相互独立。CH8–10 用 #308 的辅助形状，CH10 另给直接投影的短证。CH11–13 只用原峰的换轴概率及长度变化。

## 1　截取 #308 的源批

固定 \(M\ge1, Q\ge2, \varepsilon>0\) 和非空有限组本原横向量 \(v\)。取 \(\alpha=\min(1,\varepsilon)\)。对每个横余类可以选 \(0<|h_*|\le H\) 在该余类内，另可选 \(h_*=0\)。对每个纵余类 \(b\bmod Q\)，有单个整数
\[
     k_*\equiv b\pmod Q,\qquad cT^2\le |k_*|\le e^{\alpha T}
\]
及每个方向一只宽一的窗 \(I_v\subset[-DT,-6MT]\)，使原峰空间 \((T,1,1)\) 上有
\[
 \boxed{\quad
 \min_v\#\{(k,\ell)=(k_*,h_*v),\ \mu\in I_v\}\ge e^{4MT}.
 \quad}                                                          \tag{CH8}
\]
\(h_*\) 对纵余类共同，\(k_*\) 对所有预定方向共同。常数可依赖以上固定参数。这个结论没有要求 [G21](Consequences.md) 的第一种现象失败。

用 [#308 G7–17](Marks.md) 的 \(6M\) 版。在 \((T,R,r)\) 的辅助截面和固定热时间 \(x\) 上，先定三根短边 \(x,R,r\)，有 \(a\ge8(6M+1)\) 和 \(\sigma>0\)。再取其 G14–17 的参数 \(0<\epsilon<\min(\sigma/10,\alpha/10)\)。所选 \(h_*\) 对任一纵余类都有
\[
 p_x\{\ell=(h_*,0),\ k\equiv b\ (Q),\ |k|\ge cT^2\}
                              \ge e^{-3\epsilon T}.
\]
辅助截面仍只有一根增长边，故 **在此源端** 用 CH1。删去 \(|k|> e^{\alpha T}\) 和 \(\mu<-D_0T\) 的概率至多
\[
         C T^2 e^{-\alpha T}+e^{-4\epsilon T}
                             =o(e^{-3\epsilon T}) .                \tag{CH9}
\]
第二项是 G11 的半时界，\(D_0\) 充分大即可。无需把热概率沿形状移动。单份源根概率至多 \(e^{-2aT/3+O(1/T)}\)，故仍有至少 \(e^{(6M+3)T}\) 份源编号。按 [G1–6](Transport.md) 对每个方向保重数搬到原峰。每个方向删去 \(\mu>-6MT\) 的目标时至多损失 \(e^{6MT} Z(T,1)\le e^{(6M+1)T}\) 份。其余均在 \([-DT,-6MT]\) 内，\(D\) 可外扩。按共同的 \(k\) 和各向宽一窗元组分箱，至多 \((2e^{\alpha T}+1)(CT)^{\#\{v\}}\) 箱，故有 CH8。若用端点余量，可先分宽半窗并在删根时把右门槛向左移一。

任选一个方向，CH8 的每份归首能量至多 \(C T\)，且三整数完全相同。按 [G19–20](Consequences.md)，在原格用真正逐点非负转移核的共轭乘法，全零扇区归首能量至多 \(5CT\) 内至少有 \(e^{4MT}/2\) 份。再删去 \(\mu>-MT\) 的至多 \(e^{(M+1)T}\) 份，并分宽一窗，得
\[
 \boxed{\quad
    J\subset[-D'T,-MT],\quad |J|=1,\qquad
    \#\{k=0,\ \ell=0,\ \mu\in J\}\ge e^{MT}.
 \quad}                                                          \tag{CH10}
\]
这里 \(D'\) 随 \(M\) 改变。也可将 CH8 和 CH10 送回同一只单位立方体，用 G22–23 的 \(O(T^2)\) 上窗和 \(c'T^{4/3}\) 下窗。先把 \(M\) 加倍即有足够余量，全部指定射线与全零各自均可保留 \(e^{MT}\) 份。同一个非零 \(k_*\) 仍对所有预定射线共同。

**只证 CH10 时，可以省掉 G17、闭合剪切和共轭乘法。** 在上述辅助截面直接用 G14 首行和所有实角上迹的非负性，得 \(P_0=p_x\{\ell=0\}\ge c_\delta e^{-\epsilon T}\)。记
\[
   f(\theta)=E_{p_x}[\mathbf1_{\ell=0}\cos(2\pi k\theta)] .
\]
在联合实角迹上积分掉两横角即得 \(f\ge0\)。按 CH1 及每份亏量的符号，
\[
 0\le P_0-f(\theta)\le C T^2\|\theta\|,\qquad
     p_x\{k=0,\ell=0\}=\int f\ge c T^{-2}P_0^2.
\]
右边大于 \(e^{-3\epsilon T}\)。删除 \(\mu<-D_0T\) 后按上述单份源根上端，仍有 \(e^{(6M+3)T}\) 份全零根。只把 \(R,r\) 改为一，按 [#107 (5)](../../2026-12-14/physical-mark107/README.md) 取每步固定的正 \(\tau\) 小于两个端点。另一短边保持在固定正紧段，故加项 \(a_n(\tau,T,z)\le CT\)，倍率固定。三整数沿支都是零，原峰归首能量仍为 \(O(T)\)。删浅根及分窗即得 CH10。这条短证只用 G7–11 的选形及 G14 首行，不需要大纵整数的下端。

## 2　原峰直接投影的代价

现在两根旁观边均为一。\(Y=-\mu\)，\(B=B_n\) 沿 [#307 Short](../physical-axialband307/Short.md)，\(p_1\) 总是未倾斜的原峰权。在任意
\[
         A_m\sqrt{T\log T}\le R\le c_m T
\]
上，存在至少 \(c'_m R/\sqrt{T\log T}\) 只互不交的宽一窗
\[
 J\subset[-D_mT,-B L-c'_m R]
\]
使每只都满足
\[
 \boxed{\quad
 p_1\{k=0,\ell=0,\mu\in J\}\ge e^{-C_m R},\qquad
 \#\{k=0,\ell=0,\mu\in J\}\ge X^{1+B} e^{c'_mR}.
 \quad}                                                          \tag{CH11}
\]
这一版不需充分慢的子列。\(c_m\) 取小到 \(x=1-s/T\) 在 CH2 的适用段内，\(A_n(x)\ge x a_n\) 由同史单调性。取 \(R\le s\le2R\)，由 [#302 A7](../physical-peakturn302/Multiply.md) 有
\[
 F(s)=\log Z(T,1-s/T)\ge L+B Ls/T+\gamma_m s^2/T-O_m(1).
\]
反向用 \(Z(T,1)\le C X\)，得到
\[
 p_x\{Y<BL+\gamma_m R/2\}
     \le C_m e^{-\gamma_m s^2/(2T)}\le T^{-8}.
\]
另一侧 \(p_x\{Y>D_m T\}\le e^{-T}\) 由半时上端。CH2 给出的 \(c_m T^{-3}\) 仍留至少一半在内带。按预定整格分割，覆盖边界时容许两端各外扩一，全零在其中一格的 \(p_x\) 质量至少 \(c_m T^{-4}\ge T^{-5}\)。取该宽一格为 \(J\)，晚层时仍在 \(Y\ge BL+\gamma_m R/4\)。于是
\[
  \log\#\{k=0,\ell=0,\mu\in J\}
     \ge F(s)+(1-s/T)(BL+\gamma_m R/4)-5\log T .
\]
\(BLs/T\) 精确抵消，得 CH11 的计重。将热权换回 \(p_1\)，每份只再付 \(e^{-sY/T}\ge e^{-C_mR}\)，以及 \(Z(T,x)/Z(T,1)\ge c_m\) 的比值。

为核对窗数，沿 [#307 S29–30](../physical-axialband307/Windows.md)，[#302 L1](../physical-peakturn302/Negative.md) 在上面固定负带给每宽一格的普通 \(p_x\) 上端 \(C_m/\sqrt T\)。带外总量已小，故均值附近宽 \(c_m\sqrt T\) 只能含不到一半质量，\(F''=\operatorname{Var}_{p_x}(Y)/T^2\ge c_m/T\)。若两参数 \(s_1,s_2\) 选中的全零窗相交，取一段长二的 \(Y\) 区间包住两窗。各端点该段的全部热权至少 \(T^{-5}Z(T,x_i)\)，由中点到两端逐项乘 \(e^{\pm(s_2-s_1)Y/(2T)}\) 得
\[
 c_m (s_2-s_1)^2/T\le F(s_1)+F(s_2)-2F((s_1+s_2)/2)
            \le |s_2-s_1|/T+10\log T .
\]
因此取间距为 \(\sqrt{T\log T}\) 足够大固定倍数的网格即可。取半开格或留严格余量均可。

## 3　若要求原权只付多项式

给定 \(0<\delta<1/6\)，有一只宽一窗
\[
  J\subset[-D_m T,-(B-\delta)L],\qquad
  p_1\{k=0,\ell=0,\mu\in J\}\ge T^{-C_{m,\delta}},\qquad
  \#\{k=0,\ell=0,\mu\in J\}\ge X^{1+B-\delta}.                  \tag{CH12}
\]
取 \(s=C_{m,\delta}'\log T\)。这次低于 A7 的起点，另证
\[
            F(s)\ge L+B Ls/T-O_m(1) .                            \tag{CH13}
\]
用 [#302 Heat §二至三](../physical-peakturn302/Heat.md) 的峰头矩阵 \(H_n\)、密度矩阵 \(\sigma_n\)、斜率 \(\ell_n\)。沿任一反例列取其所用的子列。对 \(u=s/T\)，首根下界
\[
  A_n(1-u)\ge \operatorname{Tr}(\sigma_n H_n(-u))-O_m(u^4)
       \ge a_n-\log(d)/T-u\ell_n-O_m(u^2).
\]
第一步用矩阵最大本征值上控平均。第二步用首簇热熵上端 \(\log d\)。由 Heat (14)–(15)，\(-\ell_n=B L/T+O_m(T^{-1/2})\)。乘 \(T\) 后 \(s/\sqrt T+s^2/T=o(1)\)，\(Ta_n=L+O_m(1)\)，即得 CH13。系数上端若依子列，余项仍为 \(o(1)\)，统一常数用逐列反证即可。

于是 \(p_x\{Y<(B-\delta/2)L\}\le C_m e^{-\delta Ls/(2T)}\le T^{-8}\)，选 \(C'_{m,\delta}\) 充分大。其余原样用 CH2、半时界及宽一分格。在选中格上 \(Y\ge (B-\delta/2)L-1\)，有 \(p_x\ge T^{-5}\) 的全零权。回到 \(p_1\) 只付 \(T^{-O_{m,\delta}(1)}\)，计重再乘 \(Z(T,1)e^{(B-\delta/2)L-1}\)，吸收全部多项式费用即为 CH12。

本页没有把深负带改成归首近零。CH8 的 \(k_*\) 可以相当大，CH1 仍允许能窗内有热概率极小的其他整数。CH2 的积分只用于未筛的正迹，未把它直接施于能量筛选后的有符号特征函数。
