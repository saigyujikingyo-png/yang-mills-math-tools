# 不增加任何横周期时的码长必要条件

这里不要求号序均衡，也不要求 \(N_*/\beta^{1/10}\to\infty\)。保持 [主稿](Sequence.md) 的原周期和全部定义。取
\[
 R=\lfloor\min(N_*/64,\beta^{1/7})\rfloor,\qquad
 \eta=\beta^{-1/2}+R^{-5},\qquad L_\beta=\frac{\beta}{\eta^2}
                    \asymp\min(\beta^2,\beta N_*^{10}).
\]
则每个固定 \(i\ge1\)，一致于全部预定表对及 \(k\le C_0 L_\beta\)，
\[
       q_i\ \ge\ \exp(-C_i k/L_\beta)-o(1).                       \tag{17}
\]
尤其 \(k=o(L_\beta)\) 时，所有预定表对的原场平均相对半迹趋一。若某列预定码本令 \(D_t\to0\) 依概率或均值，\(t\downarrow0\)，必须
\[
       M t^{3/2}\to\infty,\qquad
       k/\min(\beta^2,\beta N_*^{10})\to\infty .                  \tag{18}
\]
原周期允许的最窄截面上至少需要 \(k/\beta^{11/6}\to\infty\)。在 \(N_*\gtrsim\beta^{1/10}\) 上，含等阶边界，这给 \(k/\beta^2\to\infty\) 的必要性。该结论对任何预定概率权成立，不包括读到外场后定码。未知最窄截面的 \(11/6\) 是否最优。

## 1　平滑余项在中点框架中的二阶界

沿主稿 §2 的 \(B'_a\)。对 \(m\le A_0\beta\)，有
\[
       E\left|\sum_{a<m}s_a B'_a\right|^2
                          \le C m\beta R^{-10}.                  \tag{19}
\]
首项常数与固定 \(A_0\) 无关。仍只需处理 \(N/\beta\to\infty\)。

给主稿 §4 的 \(\mathcal F\)，把步骤含两私键的中点在伴随表示上积分。任意两个单位四元数 \(u,v\)，中点 \(w=(u+v)/|u+v|\) 有
\[
 \|\operatorname{Ad}w-\tfrac12(\operatorname{Ad}u+\operatorname{Ad}v)\|
                                \le C|u-v|^2 .
\]
写 \(M=(u+v)/2,D=(u-v)/2\)，另一个算子为 \(z\mapsto Mz\bar M+Dz\bar D\)，用 \(1-|M|^2=|D|^2\) 即得。每只 \(Y_\pm\) 的伴随条件均值范数至多 \(r_2(6\beta)\)，直接用一根私键的中心平均。因此
\[
 \|E[\operatorname{Ad}W_a\mid\mathcal F]\|
                         \le r_2(6\beta)+C E[|v_a|^2\mid\mathcal F].
\]
由 \(\|v_a\|_p\le C_p/\beta\)，除原概率 \(O_L(\beta^{-L})\) 的记录外，所有 \(O(\beta^2)\) 步的上端同时至多 \(1-c/\beta\)，其中 \(c>0\) 固定。

对 \(a<b\)，消去共同前缀，得
\[
          B'_a\cdot B'_b=w_a\cdot\operatorname{Ad}W_{[a,b)} w_b .
\]
若 \(b-a>8R\)，再给离两端各 \(4R\) 内及其余非中段的所有私键。\(w_a,w_b\) 仅用各自两侧 \(3R\) 内的原边。中段各步保持原来的独立条件核，故
\[
 |E[B'_a\cdot B'_b]|\le C R^{-10}
        \{\exp[-c(b-a-8R)_+/\beta]+O_L(\beta^{-L})\}.
\]
坏集上用 (P6) 的四范和 Cauchy。近距直接用二范即得同一界。按 \(b\) 求和再按 \(a\) 求和即为 (19)。这一步若只对每个 \(w_a\) 用三角，会多出 \(A_0\) 因子而无法完成后面的下端。

## 2　短段损失和整段

主稿 §2 的 \(D_a\) 不用均衡条件也有二阶和 \(O(m)\)，投影后加回的均值部分二范 \(m\,o(\beta^{-1/2})=o_{A_0}(\sqrt m)\)。由 (19)
\[
 \left\|\sum_{a<m}s_a f_a\right\|_2^2\le
               C m(1+\beta R^{-10})+o_{A_0}(m).
\]
对固定 \(p\) 只用主稿的二幂分列及 \(\|w_a\|_p\le C_pR^{-5}\)，得上端 \(C_p(\sqrt m+mR^{-5})+m\,o_p(\varepsilon)\le C_{p,A_0}\beta\eta\)。于是主稿 (10)–(11) 的分段分部仍可用，右端改为 \(o_{A_0}(\eta)\)。确实固定小段的单表费用仍为 \(C_p\sqrt b/\beta\)，而前缀二阶以上的范数用刚给的 \(C_{p,A_0}\beta\eta\)。小段内删项 \(O_{p,A_0}(b/\beta)=o_{A_0}(\eta)\)，小段之间的分部费用在除以 \(\eta\) 后上极限至多 \(C_{p,A_0}/\sqrt b\)，再令 \(b\to\infty\)。所以
\[
 E(1-r_J)\le C_i |J|\eta^2/\beta+o_{i,A_0}(\eta^2),\qquad
 E(1-r_J)^2=O_{i,A_0}(\eta^4),\quad |J|\le A_0\beta.
\]
第一式主项常数不依赖 \(A_0\)。误差的二范交叉项由 Cauchy 吸收至 \(o_{i,A_0}(\eta^2)\)。

现在主稿 (13) 改为 \(C_i\eta\)，单步仍为 \(C_i/\beta\)，(14) 不变。长段从首个 \(\lfloor\beta\rfloor\) 步分开的递推给 (15) 右侧 \(C_i\eta\)。每个切口的期望误差至多 \(C_i\eta^2\)。在 \(k\le C_0\beta/\eta^2\) 下按 \(\lfloor A_0\beta\rfloor\) 步分段，切口总误差至多 \(C_{i,C_0}/A_0+o(1)\)。标量的二次余项和至多 \(O_{i,A_0,C_0}(\eta^2)\)。同一 Jensen 证明 (17)。当 \(N=O(\beta)\) 时，主稿 §5 的固定段三角已给 \(q_i\to1\)。取 \(i=1\) 并对表对的概率平均，配合 CB5 即为 (18)。
