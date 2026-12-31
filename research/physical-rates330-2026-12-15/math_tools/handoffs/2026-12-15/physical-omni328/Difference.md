# 用模数差分缩小低根计数窗

沿 [Omni (1)–(7)](Omni.md) 的同一原史、下穿峰、\(Y\asymp T\) 和全部归一。给每个横整数 \(L\) 分别取不含三整数全零者的一行，记 \(P_L=e^{-d_L}\) 为行内最大单份权，\(G_L(s)=\sum_{I_L}e^{-s d_i}\)。固定 \(A>1,\ d_L\le A\log Y\)。写
\[
 H=\log Y,\quad W=Y\sqrt H,\quad Q=Y/(D^2s),\quad
 \mathcal Q=\{q\in[Q/2,Q]: q\equiv1\bmod R\},\quad R=D! .
\]
固定 \(D\) 的顺序与 Omni 相同。只改变对 \(s\) 的限制，不改对同一谱取幂的规定。

## 1　结论

对每个固定 \(\epsilon>0\)，Omni (1)、(2) 及其逐模逐余类结论在
\(1\le s\le Y^{1-\epsilon}\) 一致成立，常数可依赖 \(\epsilon\)。特别取右端点，无需再限制 \(WP_L\)，就有
\[
 \#\{i\in I_L:0\le d_i-d_L\le(\log16)Y^{-1+\epsilon}\}
 \ \ge c_{A,\epsilon}Y^{(1+\epsilon)/2}\sqrt{\log Y}                 \tag{D1}
\]
于 \(0<\epsilon<1\)，且至少 \(c_{A,\epsilon}Y^\epsilon\) 个不同真纵整数。

更靠近端点，给定任意固定 \(\eta>0\)，存在 \(c_{A,\eta}>0\) 使
\[
 1\le s\le c_{A,\eta}Y/H
 \quad\Longrightarrow\quad
 G_L(s)\ge c_A Y^{-\eta} (W/\sqrt s) P_L^s .                        \tag{D2}
\]
若 \(WP_L\ge\exp(-A\sqrt{sH})\)，同一窗宽 \((\log16)/s\) 内至少 \(c_A Y^{-\eta}W/\sqrt s\) 份。右端点的附加条件自动满足，故宽 \(C_{A,\eta}\log Y/Y\) 的计数至少 \(c'_{A,\eta}Y^{1/2-\eta}\log Y\)。当 \(0<\eta<1/2\) 时，每个可用余类在右端点都实际有根，至少覆盖 \(c'_{A,\eta}\log Y\) 个不同真纵整数。右端点的常数要在取层极限前固定。

## 2　整数障碍

设 \(q_0\in\mathcal Q\)，\(l\ge1\) 为整数。对整数 \(j\ge1\)，只要
\[
                         Q\ge64 j R\, l^{1/j},                       \tag{D3}
\]
取 \(h_0=Q l^{-1/j}/(32j),\ h=R\lceil h_0/R\rceil\)，有 \(h_0\le h\le2h_0\)。对任一 \(q\in\mathcal Q\cap[Q/2,3Q/4]\)，\(q+ih\in\mathcal Q\) 对 \(0\le i\le j\) 成立。非零差分为
\[
 \left|\sum_{i=0}^j(-1)^i{j\choose i}\frac{l q_0}{q+ih}\right|
 =\frac{l q_0 j!\,h^j}{\prod_{i=0}^j(q+ih)}
 \in\left[\frac12(32e)^{-j},\,2\cdot8^{-j}\right].                \tag{D4}
\]
恒等式由两段相邻差分相减归纳。下端用 \(j!\ge(j/e)^j\)，上端用 \(j!\le j^j\)。右端至多 \(1/4\)。减去各项的最近整数仍是减一个整数，故距离的二项加权和至少为 (D4) 的下端。对起点均匀平均，每只像模在固定 \(i\) 时至多出现一次，起点数至少为全部的四分之一。于是
\[
 \underset{q\in\mathcal Q}{\operatorname{avg}}
       \operatorname{dist}(l q_0/q,\mathbb Z)
                \ge \frac18(64e)^{-j}.                              \tag{D5}
\]
允许不同 \(l\) 用不同步长，左侧始终是同一套固定模数的均匀平均。这里保留整数 \(l\)，没有对它取微分或连续化。

## 3　接回同一批热矩

按 Omni 第 3 节固定 \(C_*,E,D\)，\(n=2\lfloor C_*sH/2\rfloor\)，\(\xi_i=(p_i/P_L)^s\)。先取 \(Q\ge C_D H\)，\(C_D\) 固定充分大。Omni (5)–(11) 在这一段继续成立，具体核对如下。

* 任意非零频率约分后的分母 \(d\) 满足 \(D<d\le Q\)，故 \(Y/d\ge D^2s\)。两轮换基用的短边都至少 \(Ds\)，较大边至少 \(\sqrt Y\)。[Twist (16)](../physical-diaglaw326/Twist.md) 的常数先于 \(D\) 固定且不限制面积。用于尾误差的一时版只需短边至少 \(D\)。热矩次数至多 \(C_*sH\)，在 (7) 的余项乘上 \(3^n\) 后仍低于 \(O(Y^{-10s})\)。
* 当 \(L=0\) 时，不再只试五个模。记 \(N=\#\mathcal Q\ge Q/(3R)\)。任一素数幂若与 \(R\) 不互素则不整除其中任何一项，否则最多整除 \(1+\lfloor(N-1)/p^a\rfloor\) 项。故它们的最小公倍数至少为 \(\prod q/(N-1)!\ge2^N>Y^2\)，这里 \(D\ge5\) 且 \(C_D\) 可取 \(20R\) 以上。[Full (F1)](../physical-subarc320/Full.md) 已给最大单份所处的 \(0<|k|\le Y^2\)，必有可用余类命中 \(\xi=1\)。
* 第二种窗计数中的核尾误差为 \(O(e^{-c\sqrt n}(s\sqrt H/(W P_L)+1))\)。选 \(C_*\) 足够大后它为 \(O(e^{-c'\sqrt n})\)。因为 \(\log(s\sqrt H)=o(\sqrt{sH})\) 在 \(s\ge1\) 一致成立。其它 (9)–(11) 中的加性小量也可取此界。

令 \(\omega_j=(64e)^{-j}/8\)。取 \(j\) 使 (D3) 对 \(1\le l\le2\sqrt n\) 成立并且 \(e^{-c'\sqrt n}=o(\omega_j)\)。用 Omni 的两种 \(M_{\mathcal E}\) 和 \(\widetilde M_{\mathcal E}\)。若参考表 \(M_{\mathcal E_0}\ge c_0\omega_j\sqrt n\)，直接由 (7) 或 (9)、(11) 把这个下端传到全部可用表的 \(\widetilde M\)，放宽固定常数。否则 \(l=N_{\mathcal E_0}(b)\in[1,2\sqrt n]\) 于 \(1/2\le b\le1\)。对每模均匀选一张可用表。由 (D5)，
\[
 \mathbb E_{\mathcal E}|N_\mathcal E(b)-(q_0/q)l|\ge\omega_j .
\]
在 \(b\) 上积分并用 (9)–(10)，先定 \(c_0\) 充分小，即有某张表 \(M_\mathcal E\ge c_0\omega_j\sqrt n\)，再由这一张传给全部表。故在每个可用余类中下端是 \(c_A\omega_j\sqrt{sH}\)，固定一模求和得 \(c_A\omega_j W/\sqrt s\)。

## 4　选阶和余量

对 \(s\le Y^{1-\epsilon}\) 取固定 \(j>1/\epsilon\)，此时 \(Q\ge Y^\epsilon/D^2,\ 2\sqrt n\le Y\)，(D3) 一致成立，得 (D1)。对剩余范围可先用 \(\epsilon=1/2\)，只需处理 \(s>\sqrt Y\)。给定 \(\eta>0\)，取
\[
 \alpha=\min(1,\eta/(2\log(64e))),\quad
 j=\lceil\alpha H\rceil,\quad
 C_D\ge \max(20R,128R e^{1/\alpha}).
\]
在 \(Q\ge C_D H\) 满足 (D3)，且 \(\omega_j\gg Y^{-\eta/2}\)，核尾比此小。取 \(c_{A,\eta}=1/(D^2 C_D)\) 得 (D2)。只要 \(s=o(Y/H)\)，在上述意义下可取任意固定的损失幂。未证明在这一全段上常数可与 \(Y\) 无关地保住原首因子。若 \(Q\) 只剩有界个模，则 (D3) 和覆盖最大节点的最小公倍数条件都可能失败。没有据此断言谱中不同真整数的数目等于计重数。
