# 只用长方体上的一个粗层求无限空间热压

沿 [OFFSET](OFFSET.md) 的有限实段 \(|h|\le A\)，时间先取 \(t\ge1,\ t\in(4/d_v)\mathbb N\)，写 \(a=t/2\)，\(V=R^3,\ R=R_p\)。以下先固定 \(v,t,m,N\) 放大 \(p\)，再令 \(N\to\infty\)。真实 \(t\) 圆的压强极限是联合极限 [THERMAL](THERMAL.md)。所有 \(S(s)\)、\(H(s)\) 指本格本横截面的真空归一读数。\(b_i=\bar\beta+c_G\log d_i\)。

在原 \(R^4\) 上只取一层 \(X_m\) 的完整概率律 \(\rho_{m,h}\)，不需该层的真空标量。取 \(m\) 足够大，使
\[
     l(m)=\max\{l:d_l\le d_{m-1}/b_m^{D}\}\ \ge v
\]
并满足 [UV (U2)](../../2026-12-12/physical-axis84/UV.md) 的固定下限，\(D\) 采用该页足够大的常数。取 \(N>m\)。以下有固定 \(C_0,C_1\)，\(m\) 的下限可随 \(A\) 增大。

令
\[
  w_m=3/d_{l(m+1)},\qquad
  r=\lceil C_0 b_m^{D+5}\rceil/d_m,\quad q=\lfloor R/a\rfloor-1 .
\]
沿时间轴连续取 \(q\) 条长 \(a\) 的弧，其余留作接缝。每条弧的两端各退 \(r\)，以这两个位置为中心，在 \(X_m\) 上取半宽 \(w_m\) 的完整带 \(C_j,D_j\)，含起点在带内的所有正边。\(C_0\) 及 \(m\) 的下限保证这两条带的完整读锥分别在本弧最初 \(2r\) 及最后 \(2r\) 内。对任意粗层改律 \(\sigma\ll\rho_{m,h}\)，定义
\[
 {\cal L}_{m,t}(\sigma;\rho_{m,h})=
      \frac{\sum_{j=1}^q I_\sigma(C_j:D_j)-2D(\sigma\Vert\rho_{m,h})}{q t V},
 \qquad
 \Phi_{m,h}(t)=\sup_\sigma {\cal L}_{m,t}(\sigma;\rho_{m,h}).
                                                               \tag{F0}
\]
只需取有限散度。以下的 \(\Phi\) 仍依赖 \(N,p\)。有
\[
 \boxed{\quad
 \limsup_N\limsup_p |\Phi_{m,h}(t)-p_h(t)|
   \le C_A\,\frac{b_m^{C_1}}{t d_m}
                   [p_h(t/4)+e^{-c b_m^2}] .\quad}               \tag{F1'}
\]
常数允许把 \(e^{-c b_m^2}\) 的 \(c>0\) 缩小。式中没有短圆上的粗律或粗有效作用。跟 [第 89 轮 TABLE (T5)](../physical-real89/TABLE.md) 相比，不再指定短圆表作为可行条件，所有粗层改律均可。下面给出达到左侧精度的实际试验律。证明完全在原长圆上扣同一份概率律。

## 1　任意改律的上端

记本格一条路径由空间片 \(x\) 出发。最大特征值归一的核为 \(K_s\)，严格正的归一地态为 \(\varphi\)。正向参考一步核为
\(P_s(x,dy)=K_s(x,y)\varphi(y)\,dy/\varphi(x)\)，中间含原场及时间边的桥仍用原桥。开链初片律为 \(\varphi^2\)。反向公式相同，时间边取逆。记 \(Z_s=e^{S(s)}\)。生成粗场的独立随机数可按所读的时刻收入原路径，参考律交乘它们的独立律，内部转移公式不变。

在一条长 \(a\) 的弧上取任意改律 \(\nu\)。把最初 \(2r\) 的完整路径写为 \(L\)，最后 \(2r\) 的完整路径写为 \(B\)，内侧端片为 \(x,y\)，间距 \(g=a-4r\)。记 \(D^+\) 为给定起片、按 \(\nu\) 平均的正向条件散度，参照刚才的正向路径，\(D^-\) 取终片和反向路径。则
\[
 \begin{split}
 D^+&\ge D(\nu_{xy}\Vert\nu_x P_g)
                   + I_\nu(L:y\mid x)+I_\nu(L:B\mid y),\\
 D^-&\ge D(\nu_{xy}\Vert\nu_y P_g^{\rm rev})
                   + I_\nu(B:x\mid y)+I_\nu(B:L\mid x).
 \end{split}
\]
第一式先留 \(L,y,B\)，在 \(L\) 后给定 \(x\) 作一步到 \(y\)，随后给定 \(y\) 生成 \(B\) 的其余部分，按条件散度链式法则即可。每行两个信息项的和均为
\(I(L:B)-I(x:y)\)。又由于正反地态因子相消，
\[
 D(\nu_{xy}\Vert\nu_x P_g)+D(\nu_{xy}\Vert\nu_y P_g^{\rm rev})
   = I_\nu(x:y)+D(\nu_{xy}\Vert K_g^2/Z_{2g})-S(2g).
\]
这里 \(K_g^2\) 指**核值的平方**。合并给
\[
                I_\nu(C_j:D_j)\le D^++D^-+S(2g).                \tag{F2'}
\]
不要求两端同分布。额外随机数用在 \(L,B\) 内，若需固定归属，可把切割点上的随机数交给唯一相邻的内部，读锥预先留严格余量。

现按长圆参考律给定 \(X_m\) 的条件分布，把任意 \(\sigma\) 提升到长圆的原场和随机数上。散度恰为 \(D(\sigma\Vert\rho_{m,h})\)。沿保留弧外的接缝切去一个原格步，对剩余开路径，长圆与开链参考的对数密度比逐点至多 \(C(1+\beta_N)(R d_N)^3\) 的绝对值。参见 [OVERLAP](OVERLAP.md) 的单步核和地态比上端。沿正向作链式法则，给每条完整弧少记起片前的条件只使散度下降。故 \(\sum_j D_j^+\le D(\sigma\Vert\rho_{m,h})+O_{N,h}(R^3)\)。反向同样。代 (F2') 得
\[
         \Phi_{m,h}(t)\le {S(t-8r)\over tV}+o_{p\to\infty}(1).
                                                               \tag{F3'}
\]
固定 \(N\) 消去这笔接缝费用是限序的一部分。

## 2　知道短圆时如何构造接近上端的试验律

保留一段长 \(\omega\) 的重叠，\(0<\omega\le t/16\) 是 \(1/d_m\) 的倍数。取长度 \(a+\omega\) 的真实短圆路径边缘。先放置它的前 \(\omega\) 段，随后给定已有的末 \(\omega\) 段，按该边缘的条件分布再接 \(a\)。接 \(q\) 次。因短圆平移不变，每个 \([ja,(j+1)a+\omega]\) 的边缘完全正确。特别地，除剩余 \(O(t)\) 接缝外，全部长度 \(\le\omega\) 的滑动窗均正确。末端按地态一步继续，最后一个格步按原长圆桥闭合。再添独立原核随机数。记输出 \(X_m\) 的边缘为 \(\sigma_h\)。

令 \(F(s)\) 为短圆长 \(s\) 的弧边缘相对于地态开链路径的散度，\(0\le s<t\)。按 [DROP (A36)](../../2026-12-12/physical-audit84/DROP.md) 记
\[
 h_u=E_{P_t}\log\frac{K_u(X_0,X_u)}{\sqrt{\pi_t(X_0)\pi_t(X_u)}},\qquad \pi_t(x)=K_t(x,x)/Z_t.
\]
由弧端点的补弧因子，
\[
 F(s)=h_{t-s}-S(t)+D(\pi_t\Vert\varphi^2),\qquad h_t=S(t).
\]
每次接 \(a\) 所付条件散度恰为 \(F(a+\omega)-F(\omega)\)。初段和闭合按第 1 节及单步比界共付 \(O_{N,h,t}(R^3)\)。记真短圆两张对径片的互信息为 \(I_t\)。有
\[
 F(a)-F(0)=\frac{I_t-S(t)}2,\qquad
 F(a+\omega)-F(\omega)\le
          \frac{I_t-S(t)}2+C(\omega/t)S(t/4).
                                                               \tag{F4'}
\]
首式是 \(p_{XY}=K_a(X,Y)^2/Z_t\) 直接展开。后式用 \(h_s\) 递减、离散凸及 \(S(t)\le h_s\le S(s)\)。在 \(a-\omega,a\) 作差商，向左留至 \(t/4\)，即得 \(h_{a-\omega}-h_a\le C(\omega/t)S(t/4)\)。\(h_{t-\omega}\ge h_t\)。因此
\[
 \frac{2}{q}D(\sigma_h\Vert\rho_{m,h})\le
         I_t-S(t)+C(\omega/t)S(t/4)+o_{p\to\infty}(V).           \tag{F5'}
\]
没有把共同带之外的两条弧当作独立未条件化路径。

## 3　带只漏掉按热压计的费用

对 \(\sigma_h\) 中任一对 \(C_j,D_j\)，因锥在同一条弧内，互信息就是真实短圆对应量。以 \(X,Y\) 记短圆两条带中心的原片，间距 \(a-2r\)。由互信息的对称凸性 \(I_t\le I_t(X:Y)\)。在一根轴上使用 [AREA §4](../../2026-12-12/physical-axis84/AREA.md) 及 [UV (U2)–(U3)](../../2026-12-12/physical-axis84/UV.md)。每步的条件信息费用为
\[
   D_j^{\rm step}\le C\lambda_j
       \left[b_j^A H(t)/t+ V e^{-c b_j^2}\right],
       \qquad \lambda_j=1/d_{l(j)} .
\]
这里 \(A\) 在幂次中仅表示原固定次数。确实 \(t/(2\lambda_j),R/(2\lambda_j)\) 均为偶数，原 [弧延拓](../../2026-12-12/physical-axis84/BRIDGE.md) 取 \(D_\nu\le R H(t)/t\)，除复制数即得。对中心 \(X\) 的链从 \(B_m=C_j\) 逐层读到原片，在 (B9) 的外部中同时保留 \(Y,D_j\) 的顶层锥及其独立随机数。相距 \(a-2r\) 留足余量。以下采用完整胞壳，使每步移走更粗资料时都有近处固定值。另一中心同样处理。于是
\[
 I_t-I_{\sigma_h}(C_j:D_j)
 \le C {b_m^{C_1}\over d_m}
                    [H(t)/t+ V e^{-c b_m^2}].                   \tag{F6'}
\]

具体的链可采用 [RECTANGLE (Q6)–(Q11)](../../2026-12-12/physical-axis84/RECTANGLE.md) 的 \(k=1\) 完整胞壳。第 \(j>m\) 层只需读离中心 \(\le\rho_j\) 的完整胞，\(\rho_j=r_j/100\)，把 \(r_j\) 按 UV (U2) 取为 \(\lambda_j/20\) 或 \(\lambda_j/20000\)。本层壳的第一项用长 \(\lambda_j\) 的 [B1](../../2026-12-12/physical-axis84/BRIDGE.md) 计价，仍是 \(D_j^{\rm step}\) 的右边。原证明允许任意额外钉胞，(Q9) 在一根轴上只产生常数。按 (Q10) 及 [PLANES (P2)](../physical-real89/PLANES.md) 读中心的完整胞，先前一层恢复中心 \(2r_j\) 内的全部所需原边。首步用 \(w_m=3\lambda_{m+1}\ge 2r_{m+1}\)，完整读锥仍在最初或最后 \(2r\) 内。按 (U3) 对 \(\sum_{j>m}(1+C_1')^{j-m}D_j^{\rm step}\) 求和给 (F6')。

## 4　限序与精度

取 \(\omega=r\)，也允许把它提高到任意预选 \(b_m^{C'}/d_m\) 数量级并相应增大 \(C_1\)。以 \(\sigma_h\) 代入 (F0)，用 (F5')–(F6') 给下端。上端用 (F3') 及
\[
 S(t-8r)-S(t)\le C(r/t)S(t/4),\qquad H(t)\le2S(t/2).
\]
在本格上 \(S(s)/(sV)=P_{N,p,h}(s,R,R,R)-P_{N,p,h}(\infty,R,R,R)\)，取上述两极限便是 \(p_h(s)\)，参见 [THERMAL §1](THERMAL.md)。若内层只有上极限，选每个 \(N\) 充分大的 \(p\) 逼近它，沿联合极限作同一比较。故 (F1') 成立。并且 \(\sigma_h\) 代替上确界也达到 (F1') 的精度。

按 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，\(p_h(t/4)\le C_A t^{-2}\)。例如对 \(t\in4\mathbb N\)，取 \(d_m\ge t^2\) 的首个充分大层，误差至多 \(C_A t^{-5}(1+\log t)^{C_1}\)。这是原长方体单层变分值的精度，未估出变分值本身随 \(t\) 的大小。
