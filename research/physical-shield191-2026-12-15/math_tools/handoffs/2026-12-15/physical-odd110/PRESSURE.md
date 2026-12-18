# 在原段末端把压强上界的指数提高到 \(5/2\)

沿用 [主文 (1)](README.md) 和无严格初值的反设。令 \(\alpha=\log(K_x(1)/K_x(2))\)。则
\[
   \liminf\frac{-\log b(t)}{N\ell}\ge\frac52,\qquad
   \liminf\frac{-\log\alpha(t)}{N\ell}\ge\frac12.                 \tag{P1}
\]
这里 \(-\log0=+\infty\)。对旧段内任意固定正比例之后的点，改用相应前缀也成立。本页没有把旧段内的绝对二阶矩界套用到未测的将来。

## 1　两张表及一份减法

固定 \(0<\kappa<1\)，写 \(B=2^{\kappa N}\)，其中 \(N\) 是段长。主文 (5)–(8) 用稍大的 \(\kappa'<1\)。在末点单位下记 \(b=b(t)\)，并用
\[
 F(v)=Z_N(v;1,1,1)=\sum e^{v\lambda_i},\qquad
 G(v)=Z_N(v/8;2,2,2)=\sum e^{v\mu_i}.
\]
于是
\[
 \begin{split}
 &\max\lambda_i=b,\qquad \max\mu_i\le3b/4,\qquad
        b\le B^{-1+o(1)},\qquad |\log b|\le B^{o(1)},\\
 &\log(F(1/2)+G(1/2))\le B^{o(1)},\qquad
        \sup_{1\le v\le4}|F(v)-G(v)|\le e^{-cB}.                  \tag{P2}
 \end{split}
\]
第一行最后一项来自无初值时 \(b\ge c Z_N(1;1,1,1)^{-9}\)，见 [WINDOW §5](../../2026-12-14/physical-propagate107/WINDOW.md)。最大指数的比较用 P3，最后一项用紧盒的三次半移，时间不需增长。

[ODD (O5)–(O8)](../../2026-12-14/physical-cubelog109/ODD.md) 的偏移网格末点单位与本页相差固定倍率 \(1\le d\le2\)，即 \(u(t)=d u_{\rm last}\)。记 \(c_0=d^4 c_{\rm last}\)，\(H=h_{\rm last}\)。一份四体积减法同时给出
\[
 |c_0|=o(N),\quad
 |e^{-v c_0}F(v)-H|\le e^{o(N)}\quad(v=1,2),\qquad
 \sum_i(\mu_i-c_0)^2 e^{\mu_i-c_0}\le e^{o(N)}.                  \tag{P3}
\]
确实第二张表在旧网格单位下用时间 \(dv/8\) 和空间 \((2d,2d,2d)\)，故指数平移量仍为 \(c_0\)。不需要额外将 \(H|c_0|\) 上控。

还有对每个 \(0<h<1\) 的计数
\[
          \#\{i:-B\le\mu_i,\ |\mu_i-c_0|>h\}
                        \le h^{-2}e^{o(N)}.                       \tag{P4}
\]
说明远负段的来源。取 \(L=1+\max_n\Lambda_n=o(N)\)，最大值仅取 [主文第 2 节](README.md) 的旧网格。若 \(\mu_i-c_0\ge-C_1 L\)，用 (P3) 即可。对剩下部分，在旧末层空间 \((2d,2d,2d)\) 的频率为 \(-\lambda_i^*=(8/d)(c_0-\mu_i)\)。用 \([q/4,q/2]\) 覆盖至 \(C_2 B\) 只需 \(O(N)\) 个二进 \(q\)。它们均小于该空间的 \(W_{\rm last}\)，因为取了稍大的 \(\kappa'\) 并用紧盒 R2。套用 [POWER (P7)–(P11)](../../2026-12-14/physical-winaudit107/POWER.md) 在 [ODD §3](../../2026-12-14/physical-cubelog109/ODD.md) 的同一减法版本，将各层 \(\Lambda_n\) 一律增大至 \(L\)，从 \(q/L\) 退到固定门槛。取 \(C_1\) 充分大以允许开始；最多退 \(N/4+O(1)\) 层，连同移动短端仍在可用原段内。停止层的根数至多 \(C e^{C L}\)，与固定紧盒内的 \(d\) 无关。这就得到 (P4)。

## 2　主簇不能离开零太远

任取固定 \(0<\epsilon<1/10\)，写
\[
        h=B^{-1/2+\epsilon},\qquad L_0=\lfloor B^{1-\epsilon}\rfloor,
        \quad z_v=e^{v/L_0}.
\]
对右谱任意一组至多 \(B^{1-2\epsilon+o(1)}\) 个例外根的指标 \(I\)，取多项式
\[
 R_I(z)=\prod_{i\in I}\left(\frac{z-z_{\mu_i}}{z_b-z_{\mu_i}}\right)^2 .
\]
用 \(\|\cdot\|_1\) 表示幂系数绝对和。由 (P2)，每个分母至少 \(b/(4L_0)\)，故
\[
           \log\|R_I\|_1\le C |I|\log(C L_0/b)
                         \le B^{1-2\epsilon+o(1)}=o(L_0).         \tag{P5}
\]
以下构造 \(P\ge0\) 于实轴、\(P(z_b)=1,\ \deg P\le3L_0,\ \log\|P\|_1=o(B)\)。每一幂分别用 \(1+k/L_0\) 时长，(P2) 给
\[
 1\le e^b\le\sum_i e^{\lambda_i} P(z_{\lambda_i})
               \le\sum_i e^{\mu_i}P(z_{\mu_i})+o(1).              \tag{P6}
\]
且右边 \(\mu_i<-B\) 的总贡献至多 \(\|P\|_1 e^{-B/2}G(1/2)=o(1)\)。

若 \(c_0\le-2h\)，取 \(I\) 为 (P4) 中的全部例外根，再置
\[
               P(z)=R_I(z)\left(\frac{z-z_{c_0}}{z_b-z_{c_0}}\right)^{2L_0}.
\]
分母至少 \(c h/L_0\)，所以 \(\log\|P\|_1\le O(L_0\log B)=o(B)\)，次数条件由 (P4) 成立。中心区 \(|\mu_i-c_0|\le h\) 的括号绝对值至多
\((e^{h/L_0}-1)/(e^{2h/L_0}-1)\le1/2\)。用 (P5) 及 \(G(1/2)\) 得中心区加权和趋零，违反 (P6)。因此 \(c_0>-2h\)。

## 3　只剩很短的右谱区间

现在只取 \(I=\{i:-B\le\mu_i<-3h\}\)，仍有 (P4)–(P5)。令 \(a=z_{-3h},\ d_0=z_{3b/4}\)，\(U(z)=(2z-d_0-a)/(d_0-a)\)。取
\[
           P(z)=R_I(z)\left[\frac{T_{L_0}(U(z))}
                                         {T_{L_0}(U(z_b))}\right]^2 .
\]
\(T_n\) 为第一类切比雪夫多项式。因 \(b=o(h)\)，有 \(d_0-a\asymp h/L_0\)。用 \(T_{n+1}=2xT_n-T_{n-1}\) 得 \(\log\|P\|_1=O(L_0\log B)=o(B)\)。关键的是在 \([a,d_0]\) 上，每个例外因子都介于零和一之间，**不用** (P5) 的粗范数。又 \(U(z_b)-1\asymp b/h\)，用 \(T_L(\cosh v)=\cosh(Lv)\)，得到
\[
         \max_{[a,d_0]} P\le4\exp(-c L_0\sqrt{b/h}).
\]
如果 \(b\ge B^{-5/2+4\epsilon}\)，有 \(L_0\sqrt{b/h}\gtrsim B^{\epsilon/2}\)，压住 \(\log G(1/2)=B^{o(1)}\)，再次与 (P6) 矛盾。于是 \(b<B^{-5/2+4\epsilon}\)。

最后 \(F(1)\ge\exp((8/5-o(1))N\ell)\) 可由 [主文 (7)、(9)–(12)](README.md) 在稍后 \(m\) 的 \(K_{x_m}(1)\) 下端及 \(K_{x_m}(1)\le K_t(1)e^{o(1)}\) 得到（先固定任意接近一的增长指数）。故 \(H\ge\exp((8/5-o(1))N\ell)\)。由 (P3)
\[
       b-\alpha(t)=\log(F(2)/F(1))
                   =c_0+O(e^{o(N)}/H).
\]
已得 \(c_0>-2h\)，故 \(\alpha(t)\le b+2h+e^{o(N)}/H\)。分别令 \(\epsilon\downarrow0,\ \kappa\uparrow1\)，证明 (P1)。

本页的常数不能直接用于测量。用旧网格的绝对误差识别聚簇，先消去远根再分离首根。若把 (P5) 的全局范数用到最后的短区间，即使已知 (P4)，该证明也会损失 \(5/2\) 的指数。
