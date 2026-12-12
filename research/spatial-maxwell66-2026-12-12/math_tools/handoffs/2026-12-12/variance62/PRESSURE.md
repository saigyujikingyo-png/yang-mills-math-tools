# 越过四次根的普通热圆上端

本页接 [WICK (45)](WICK.md) 和[主稿 (14)–(27)](../relative-pressure61/PRESSURE.md)。全程用原 Wilson 作用、同一格距、同一裸耦合、同一完整 Gauss 投影及全部空间扇区。群为固定正维紧矩阵 Lie 群，表示忠实酉。以下先用格步计时。\(S(n)\) 表原转移除以最大本征值后的对数幂迹，\(S_2(n)=2S(n)-S(2n)\)。三条空间周期为 \(X_i\)，格点数 \(V=\prod_i X_i\)。

## 1　普通双圆的上端

设 \(h=\log(2+\beta)\)，取足够小的固定 \(c_G>0\)，令
\[
     m=2\left\lfloor c_G\beta^{2/7}h^{-12/7}\right\rfloor,\quad
        M=2m,\quad \zeta=\beta^{-6/7}h^{43/7}.
                                                                    \tag{46}
\]
在 \(\beta\) 充分大、全部 \(X_i\ge M\) 时，任一实数 \(n\ge m\) 满足
\[
 \boxed{\qquad
        0\le S(n)\le S_2(n)\le
               C_G h\prod_{i=1}^3(X_i/m-1)
                                 \le C'_G V\zeta .
 \qquad}                                                           \tag{47}
\]
因此[第 61 轮 (71)](../variance61/HARDY.md) 长圆上端的 \(\beta^{-3/4}\log(2+\beta)\) 在这里改进了幂，允许更多的对数。式 (47) 单独给长圆上端。更长尺度和固定幂步数的渐近常数分别见 [BOOTSTRAP](BOOTSTRAP.md) 与 [THIN](THIN.md)。

证明。由 \(\log(2m)^3 m^{7/4}/\sqrt\beta\le C c_G^{7/4}\)，可满足 [RECT (1)](RECT.md)。在三个空间长度全为 \(M\) 的辅助原格上，写 \(F(n)=\log Z^{\rm raw}(n)\)。则
\[
     0\le S_2(m;M,M,M)=2F(m)-F(2m)\le C_G h .                      \tag{48}
\]
确实 (45) 的两条圆都满足偶周期条件，长度 \(m\) 的两盒总体积恰为长度 \(2m\) 的一盒体积。主项中包括 \(\beta^{-1} c_G^{(1)}\) 的全部体积系数逐项相消。若只用 \(C m^4/\beta\) 的绝对误差，(48) 在此尺度上不能由该误差推出。

沿一条空间轴将 \(M\) 延长到 \(X\ge M\)，另两条轴长度任意固定。记 \(F(u,v)\) 为时间长度 \(u\)、该轴长度 \(v\) 的原对数配分。保持其余周期，交换两轴有 \(F(m,M)=F(M,m)\)。沿被延长轴读转移，分别在时间周期 \(M\) 取 \(m\) 步热概率 \(w\)，在时间周期 \(m\) 取 \(M\) 步热概率 \(z\)。这两组概率用未归一本征值的相应幂除以幂迹。由周期交换，
\[
 \begin{split}
    Q_M&=\exp[F(M,M)-2F(m,M)]=\sum_j w_j^2,\\
    Q_X&=\exp[F(M,X)-2F(m,X)]
          =\frac{\sum_j w_j^{X/m}}{(\sum_j z_j^{X/M})^2}
             \ge Q_M^{X/m-1}.
 \end{split}                                                       \tag{49}
\]
分母至多一，分子在概率 \(w_j\) 下用 Jensen 即可。这个延伸即[第 55 轮第 4 节](../pressure55/README.md) 的同轴不等式。依次延伸三条空间轴，由 (48) 即得 \(n=m\) 的 (47)，不需要目标空间为偶周期。实幂 \(S(n)\) 递减且凸，故 \(S_2(n)\) 也递减，完成证明。最后 \(h/m^3\asymp\beta^{-6/7}h^{1+36/7}=\zeta\)。

另对任意 \(8\le n<m\)，当 \(n\) 足够大使前述辅助盒证明可用，可取 \(m'=2\lfloor n/2\rfloor\) 重作 (48)–(49)。有统一上端
\[
                 S_2(n)/V\le C_G\big(h n^{-3}+\zeta\big) .         \tag{50}
\]
有界 \(n\ge3\) 可按第 61 轮 (41) 处理，故可扩至所有 \(n\ge3\)。中间尺度可以同时取本式与第 61 轮结果中较小的一项。

## 2　代回主稿的四个原圆

令 \(R\ge2\) 为物理空间边长，\(a_{\rm lat}\) 为物理格距，\(L=R/a_{\rm lat}\)，\(V=L^3\)。此处的 \(a_{\rm lat}\) 与前面标示平坦图的群元四元组不同。置 \(n=t/a_{\rm lat}\)，保持 \(L\ge M,\ m\le n\le L/2\)。[主稿 (14)、(16)](../relative-pressure61/PRESSURE.md) 直接给
\[
 \begin{split}
     0\le\mathcal B_R(t)
      &= F(n)+F(2L-n)-2F(L)+[2F(L)-F(2L)]/R\\
      &\le S_2(n)-(1-1/R)S_2(L)
         \le C_G V\zeta .
 \end{split}                                                       \tag{51}
\]
本式中的 \(F\) 仍以格步计。若保留相消，\(A_R=S_2(L)\)，\(J_R(t)=\Xi_1(n,L)\) 正是[第 61 轮 (49)](../variance61/EXCESS.md) 的三圆。此时不应再把 \(K=V\) 的三圆代理看成同一个量。上端 (51) 用了两个普通长度 \(n,2n\)，无须独立的斜环条件。

沿十月裸族 \(\beta\asymp\log(1/a_{\rm lat})\)，固定 \(R\) 的任意正物理 \(t\le R/2\) 最终满足这些尺寸限制。可证的体积上端仍然只是
\[
 \frac{\mathcal B_R(t)}{R^3}
       \le C_G a_{\rm lat}^{-3}
               [\log(1/a_{\rm lat})]^{-6/7}
                     [\log\log(1/a_{\rm lat})]^{43/7}.
\]
细化时该上端发散，不能用于主稿 (24)–(26) 的定隙。把同一个长空间轴反复分段延伸也不会自动改善这一点。若分成比例 \(r_j\ge1\) 的延伸，单步的系数为 \(2r_j-1\)，总系数至少 \(2\prod_j r_j-1\)，这是从
\((2r-1)(2s-1)-(2rs-1)=2(r-1)(s-1)\ge0\)
归纳得到。仅按 (49) 分次不会胜过一步。

## 3　共同有限谱的误差

以 \(A\) 为原转移，取[第 56 轮 (5)–(7)](../charge-pressure56/README.md) 给出的有限荷压缩 \(B\)，有
\(-u d_\eta\le\log\operatorname{Tr}B^u-\log\operatorname{Tr}A^u\le0\)
对全部正整数 \(u\)，其中 \(d_\eta=-\log(1-\eta)>0\)。记 \(S_B\) 由 \(B\) 除以自己的最大值 \(\lambda_B\)。给定 \(2m\le n\le L/2\) 及 \(v>0\)，在 \(B\) 中保留正谱
\(\lambda\ge \lambda_B\exp[-(S_B(m)+v)/(n-m)]\)，其余置零，得 \(B_*\)。由 [NEUTRAL (74)](../variance61/NEUTRAL.md) 的同一幂迹比较及 (47)，
\[
 \begin{split}
    \log\operatorname{rank} B_*&\le 2C_G V\zeta+2m d_\eta+v,\\
    |\mathcal B_R^A(t)-\mathcal B_R^{B_*}(t)|
         &\le 2L d_\eta+2[-\log(1-e^{-v})].
 \end{split}                                                       \tag{52}
\]
第二式直接用 (51) 第一行的四个对数幂迹线性组合。系数为
\(1,1,-2+2/R,-1/R\)，乘长度的正负总量均为 \(2L\)。从 \(B\) 到 \(B_*\) 每个长度的对数误差在 \([\log(1-e^{-v}),0]\) 内，正系数和为二，负系数绝对值和至多二。这里 (52) 只取整数格步，且四个周期共用一个矩阵。比如 \(\eta=1/(\beta L),v=\log\beta\)，得绝对误差 \(O(1/\beta)\) 和对数秩 \(O_G(V\zeta)\)，因 \(V\zeta\gtrsim h\)。计算误差有界不表示被计算的 \(\mathcal B_R^{B_*}\) 在物理尺度已有适当上端。

