# 用较小的四维原圆控制整圆压强

第 175 轮，ED1–20。先给逐格不等式，再用 [四轴 UV 上端](../../2026-12-12/physical-axis84/UV.md) 选取尺度。全部积分都用基本表示 \(SU(2)\)、正边概率 Haar、单位四元数、基本半迹和每张正面一次。棋盘一节仅需反射及普通正转移，不用硬号和副本核。令
\[
 V=L^4,\quad S=\sum_p(1-\Re U_p),\quad Y=\beta S,\quad
 F_l(s)=l^{-4}\log\int_{l^4}e^{-s S},\quad
 A_l=Y/l^4,\quad a_l=E_{\rho_{l,\beta}}A_l=-\beta F_l'(\beta).
 \tag{ED1}
\]
下标 \(l\) 指新取的四边格数，仍用相同的 \(\beta\)。\(\rho_{l,\beta}\) 取普通周期边界，\(0\le A_l\le12\beta\)。在 \(L\) 上的相对倾斜和对称差记为
\[
 D_l(t)=F_l(\beta(1+t))-F_l(\beta)+a_l t,\qquad
 D_l(t)+D_l(-t)=\Delta_l(t).
 \tag{ED2}
\]
有 \(D_l(t)\ge0\)，它是中心化对数矩母函数除以体积，指数内取 \(-t(Y-EY)\)。

## 1　输入只在原点取值

令 \(H=2^{J+1}\le L\)，\(J\) 是非负整数，取
\[
 h_j=2^{-j}H,\quad \ell_j=h_j/2,\quad v_j=\ell_j^4,\quad
 u_j=\sqrt{B/v_j}=4^j u_0,\quad \lambda=u_0=4\sqrt B/H^2 ,
 \qquad 0\le j\le J.
 \tag{ED3}
\]
\(u_j\) 是作用密度误差，本页不取物理长度的含义。令
\[
 B\ge 16(1+\beta)^2+4\log(2+L),\qquad
 \max_{0\le j\le J} v_j\big(F_{h_j}(\beta)-F_L(\beta)\big)\le B,
 \qquad \lambda\le 1/16 .
 \tag{ED4}
\]
取固定 \(A\ge1\)。要求每个满足 \(3A u_j<12\beta\) 的 \(j\) 有
\[
 \boxed{\quad
   \Pr_{\rho_{h_j,\beta}}\{|A_{h_j}-a_{h_j}|>A u_j\}
                           \le e^{-128 B} .
 \quad}                                                         \tag{ED5}
\]
这是待证的单层表。等价的阈值单位是 \(|Y-EY|/h_j^2>4A\sqrt B\)。正负两边可分别检验。各盒中心可分别换成任意预定的 \([0,12\beta]\) 内实数，下面用均值写。不同 \(j\) 的中心无须另证接近。阈值与上端的常数并未优化。

**定理。** ED4、ED5 蕴含
\[
 0\le D_L(t)\le292 A^2
  \begin{cases}
        t^2,&\lambda\le |t|\le1/16,\\
        \lambda |t|,& |t|\le\lambda .
  \end{cases}                                                    \tag{ED6}
\]
在检验中从未变动历史的裸点。证明借辅助矩母函数导出倾斜估计，不假设偏移点也有指定历史。\(H\) 不要求整除 \(L\)。

## 2　四轴反射及二次迹

按 [U92](../physical-uniform147/README.md) 在每个单位四维格胞 \(c\) 赋
\(\mathcal Y_c=\tfrac\beta4\sum_{p\subset c}(1-\Re U_p)\)。对 \(H^4\) 的第 \(j\) 层二进分块 \(\mathcal P_j\)，每块含 \(\ell_j^4\) 个格胞，记
\[
 z_C=v_j^{-1}\sum_{c\in C}\mathcal Y_c,\qquad
 E_C^\pm=\{\pm(z_C-a_{h_j})>A u_j\},\qquad C\in\mathcal P_j .
 \tag{ED7}
\]
闭块可共享壁边，面权仍按所在格胞给四份。任一轴反射把这个读数送到反射块同一读数。取同一个方向的符号。对于任意子族 \(\mathcal D\subset\mathcal P_j\)，有
\[
 \Pr_{H,\beta}\Big(\bigcap_{C\in\mathcal D}E_C^\pm\Big)
 \le \left[
 e^{v_j(F_{h_j}(\beta)-F_H(\beta))}
 \Pr_{h_j,\beta}\{\pm(A_{h_j}-a_{h_j})>A u_j\}^{1/16}
 \right]^{|\mathcal D|}.
 \tag{ED8}
\]
空子族取一。先说明两次比较的次序。

1. 沿第一轴把有标记的积分切成 \(q=H/\ell_j\) 个宽 \(\ell_j\) 的整层，给定端片的空间边后积掉层内其余边。每个闭层的核 \(T_i\) 同时含本层全部标记。因层内标记只读整宽的块均值，时间反射保核，故 \(T_i=T_i^*\)。端片的磁面用两半权，跨片的电面完整保留。普通核带 Gauss 平均。紧空间和有界核足以用 HS 及所有 \(q\ge2\) 的 Schatten 范数。标记核允许有负谱。\(q\) 偶，Hölder 给
\[
 |\operatorname{Tr}T_1\cdots T_q|
        \le \prod_{i=1}^q(\operatorname{Tr}T_i^q)^{1/q}.
 \tag{ED9}
\]
   每个幂迹将第 \(i\) 层向本轴重复 \(q\) 次。其余三轴依次如此，每个原块出现一次，幂为 \(q^{-4}\)。未标记块得到普通 \(H^4\) 配分，除去全部普通因子，留下每个有标记块一份 \(\Pr_{H,\beta}\{\mathcal P_j\text{ 的全部块有标记}\}^{q^{-4}}\)。
2. 此时才缩短轴。在全标记图上同一层核记为 \(T\)，有
\[
 (\operatorname{Tr}T^q)^{1/q}\le(\operatorname{Tr}T^2)^{1/2}.
 \tag{ED10}
\]
   在每根轴施用，另三轴仍为整数个闭块。令 \(Z_{\mathrm{all}}(h)\) 表在相同块宽 \(\ell_j\) 处全标记的未归一积分，得 \(Z_{\mathrm{all}}(H)^{1/q^4}\le Z_{\mathrm{all}}(h_j)^{1/16}\)。右边每轴两块，所有块均严格过同一侧的线，则整盒均值也严格过线。分母为 \(\exp(v_j F_H(\beta))\)，由此得 ED8。若在第一步对稀疏的有标记层直接缩轴，会按完整横截面多付压强差。

无插入时普通一步转移是正算子，核分解见 [第 83 轮 §2](../../2026-12-12/physical-rg83/THEOREM.md)。任意正耦合下用 Schatten 范数单调性逐轴缩短，有 \(F_L\le F_H\le F_{h_j}\)，无需整除及偶数格数。因而 ED4、ED5 给出
\[
 \Pr_{H,\beta}\Big(\bigcap_{C\in\mathcal D}E_C^\pm\Big)\le e^{-7B|\mathcal D|},
 \qquad
 |a_H-a_{h_j}|\le A u_j+24\beta e^{-7B}\le 2A u_j .
 \tag{ED11}
\]
第二式用 \(E_{H,\beta}z_C=a_H\) 和单块两边尾界。最后一步由 \(H\le L,\ u_j\ge L^{-2}\) 及 ED4。以上只在需要检验的各层使用。

## 3　逐个高值块继续细分

对符号 \(\sigma=\pm1\) 写 \(b_C=(\sigma(z_C-a_H)-3A u_j)_+\)。令 \(K_j\) 数第 \(j\) 层中 \(\sigma(z_C-a_H)>3A u_j\) 的块。在 \(3A u_j\ge12\beta\) 时取 \(K_j=0\)，此处 \(b_C=0\)。其余层的标记均被 ED7 同侧事件包含。ED11 对任意预定子族给出联合尾，故对 \(s\ge0\)
\[
 \log E_{H,\beta}e^{sK_j}
   \le \frac{H^4}{v_j}\log\big(1+e^{-7B}(e^s-1)\big)
   \le \frac{H^4}{v_j}e^{-7B+s}.
 \tag{ED12}
\]
只需展开每块的 \(1+(e^s-1)\mathbf1\)。未假定标记独立。

由 \(u_{j+1}=4u_j\) 及子块均分，有
\[
 v_j b_C\le
    9A u_j v_j\mathbf1_{\{b_C>0\}}+
    \sum_{C'\ {\rm 子块}}v_{j+1} b_{C'} .
 \tag{ED13}
\]
当 \(b_C=0\) 右边非负。否则先扣除两层阈值之差，再逐子块取正部。末层 \(u_J=\sqrt B\ge4\beta\)，所以对任意 \(0\le i\le J\)
\[
 \sigma(Y_H-H^4 a_H)\le
     3A u_i H^4+\sum_{j=i}^{J-1}9A u_j v_j K_j .
 \tag{ED14}
\]
这里 \(Y_H\) 是 \(H^4\) 上的总作用。一个稀少而极高的块只在本层付相邻阈值差，剩余量必须在子块上再次出现。

给 \(\lambda\le |t|\le1/16\)，取满足 \(u_i\ge12A|t|\) 的最小 \(i\)，不存在取 \(J\)。则 \(u_i\le48A|t|\)。若 \(i<J\)，取
\[
 w_j=\tfrac34\,4^{-(j-i)},\qquad
 \sum_{j=i}^{J-1} w_j\le1,\qquad
 \frac{9A|t|u_j v_j}{w_j}=\frac{12A|t|}{u_i}B\le B .
 \tag{ED15}
\]
余权给常数一。对 ED14 取 \(\sigma=-\operatorname{sgn}t\)，用 Hölder 逐层合并 ED12。层间完全可以相关，得到
\[
 D_H(t)\le 3A |t|u_i+\sum_{j=i}^{J-1}
                        \frac{w_j}{v_j} e^{-6B}
              \le 144A^2 t^2+ e^{-6B}.
 \tag{ED16}
\]
\(i=J\) 时和为空。由 \(e^{-6B}\le\lambda^2\)、ED4 的 \(j=0\) 及无标记单调性，
\[
 D_L(t)\le\Delta_L(t)\le \Delta_H(t)+2(F_H(\beta)-F_L(\beta))
             \le 292A^2 t^2 \qquad (\lambda\le |t|\le1/16).
 \tag{ED17}
\]
最后在两侧各自用从零到 \(\pm\lambda\) 的凸割线，得 ED6。中心 \(a_L\) 可保留实际的导数值。小盒导数未替换到大盒公式中。

## 4　次数、中心和失效量

ED5 可改为单个偶数矩。设 \(p=\lceil64 B\rceil\)，令
\[
 R_h=\frac{\|(Y_h-EY_h)/h^2\|_{2p}}{\sqrt p}.
 \tag{ED18}
\]
若每个所需盒 \(R_{h_j}\le C_0\)，取 \(A\ge\max(1,8C_0)\) 即可。Markov 给
\((C_0\sqrt p/(4A\sqrt B))^{2p}\le (9/32)^{2p}\le e^{-128B}\)。
也可将分子换成两份独立 \(Y_h-Y_h'\) 的同阶范数，条件 Jensen 给原式。若以 \(Y_h\) 的原始矩作计算，必须用共同 \(\beta\) 后才作中心化，可直接用两个独立副本之差取偶数次幂。

更直接，令
\[
 Q_h(B)=\inf\{r\ge0:
       \Pr_{h,\beta}(|Y_h-EY_h|> r\,h^2\sqrt B)\le e^{-128B}\}.
 \tag{ED19}
\]
取分位本身也满足右边的不等式。ED5 只需 \(Q_{h_j}\le4A\)。若沿某列 ED4 成立，而
\[
 \sup_{0<|t|\le 1/16}\frac{D_L(t)}{t^2+\lambda |t|}
       \longrightarrow\infty ,
 \quad\text{则}\quad
 \max_j Q_{h_j}(B)\to\infty,\qquad \max_j R_{h_j}\to\infty.
 \tag{ED20}
\]
这是逆否结论，每次只定位到至少一只小盒，两次最大值不必在同一只盒上。若取使 \(Q_h\) 最大的盒，则其 \(R_h\) 也发散，因为 \(2p\) 阶范数至少为任意较低分位值乘 \(e^{-128B/(2p)}\)。该断言没有在 \(\beta\) 上取平均。
