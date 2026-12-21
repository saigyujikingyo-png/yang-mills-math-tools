# 同层原子与三向无限压强的定量比较

沿用[主稿 §3](README.md)的共同剩余聚点和全部固定层移上的首指数消失。记 \(\mathcal P_n(\,\cdot\,)=u_n^4 P(u_n\,\cdot\,)\)，于是 \(a_n(t,y,z)=tyz\mathcal P_n(\infty,t,y,z)\)。先给一个不要求 \(X_n b_n^2\) 有上端的有限形状比较，再在临界子列上读取三向无限压强。

## 1　只用两份配对谱的有符号一阶和

固定 \(0<\tau<t<t'\)，\(r=(t'-\tau)/(t-\tau)\)，\(y,z>0\)。以
\[
 U_n=yz\,\mathcal P_n(\infty,\infty,y,z),\qquad
 \beta_n(t)=a_n(\tau,y,z)+(t-\tau)U_n,\qquad
 C_n=r\beta_n(t')-\beta_n(t)
\]
记[横轴有序比较 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)在这两端的修正。则 \(C_n\ge0,\ C_n\to0\) 且
\[
 \boxed{\quad
 A_G(t,y,z)-r^2 A_G(t',y,z)
          \le \liminf_n X_n\, a_n(t,y,z)\, C_n .
 \quad}                                                            \tag{N19}
\]
关键是右端只用第一端的首指数一次。若在加上 \(\beta\) 后直接平方，平方费用会留下两个短端因子。

写配对的原指数为 \(\lambda_i,\lambda'_i\)，省略层号。由 (R2)，
\[
 0\le D_i=\lambda_i-r\lambda'_i+C_n,\qquad
 \lambda_i^2-r^2(\lambda_i')^2
     \le 2\lambda_i(\lambda_i-r\lambda'_i)
     \le 2a_n(t,y,z)D_i-2C_n\lambda_i .                            \tag{N20}
\]
第一式来自 \(\beta_n(t)-\lambda_i\le r(\beta_n(t')-\lambda'_i)\)。第二式留下一个非负平方，第三式才用首指数。对 \(\mathcal I=\{i:|\lambda_i|\le\epsilon\}\)，有
\[
 |\mathcal I|=h_n+O_\epsilon(1),\qquad
 \sum_{\mathcal I}\lambda_i=O_\epsilon(1),\qquad
 \sum_{\mathcal I}\lambda'_i=O_\epsilon(1).
\]
前两项用 [#107 (3)](../../2026-12-14/physical-mark107/README.md)。窗外在时间一的热权及一阶热和绝对值用二阶和支付，窗内由 \(e^\lambda\lambda=\lambda+O_\epsilon(\lambda^2)\) 和 \(e^\lambda=1+\lambda+O_\epsilon(\lambda^2)\) 还原。对末项，(R2) 另一向保证配对像含 \(|\lambda'|\le \epsilon/(2r)\) 的全部编号，并含在 \(|\lambda'|\le 2r\epsilon\) 内，均对该固定 \(\epsilon\) 和充分晚层成立。两窗间有界个根可按绝对值求和。因此 (N20) 在 \(\mathcal I\) 相加至多付 \(2h_n a_n(t,y,z) C_n+o_\epsilon(1)\)，这里 \(o_\epsilon(1)\) 先随 \(n\) 消失。左端第二份平方取 \(2r\epsilon\) 整窗作上端。选连续端点先送 \(n\to\infty\)，再令 \(\epsilon\downarrow0\)，用二阶测度的零点质量 \(2A_G\) 及 \(X_n=h_n+O(1)\) 即得 (N19)。

## 2　在临界子列上消去两根旁观方向

现在只在 \(X_n b_n^2=O(1)\) 的子列使用。令
\[
  d_n(t)=\sqrt{X_n}\,t\,\mathcal P_n(\infty,\infty,\infty,t)
      \quad(t\ge1).
\]
这里 \(d_n\) 是压强读数，区别于主稿的单根偏差 \(d_i\)。对任意 \(1\le\tau<t\) 和 \(r>1\)，\(t'=\tau+r(t-\tau)\)，有
\[
 \boxed{\quad
 \liminf_n d_n(t)d_n(\tau)
        \ \ge\ \frac{C_G(t)-r^2 C_G(t')}{r-1}.
 \quad}                                                            \tag{N21}
\]
证明用
\[
 C_n=(r-1)[a_n(\tau,y,z)+(r+1)(t-\tau)U_n].
\]
对 \(s\ge1,\ y,z\ge1\)，[逐轴压强 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md) 给
\[
 0\le \frac{a_n(s,y,z)}{yz}
        -s\mathcal P_n(\infty,\infty,\infty,s)
          \le s b_n (y^{-2}+z^{-2}),\qquad
 0\le\frac{U_n}{yz}\le b_n(y^{-2}+z^{-2}).
\]
后一条将两根有限边依次放开，四向全无限压强已经减去。于是 (N19) 除以 \(y^2 z^2\)，右端与 \((r-1)\liminf d_n(t)d_n(\tau)\) 的差至多 \(O_{\tau,t,r}(y^{-2}+z^{-2})\)。在已取层极限后依次送 \(y,z\to\infty\) 即得 (N21)。这一步必须保留临界上端。

又由 (P3)，\(d_n(t)\le(\tau/t)d_n(\tau)\)。用 \(r\downarrow1\)，或保留全部实 \(r\)，得到
\[
 \boxed{\quad
 \liminf_n d_n(\tau)^2
 \ \ge\ \sup_{t>\tau,\ r>1}\frac{t}{\tau}
             \frac{C_G(t)-r^2 C_G(\tau+r(t-\tau))}{r-1}
 \ \ge\ \sup_{t>\tau}\frac{t}{\tau}
                 [-2C_G(t)-(t-\tau)C'_G(t)] .
 \quad}                                                           \tag{N22}
\]
若无严格初值，\(C_G(t)>0\) 且 \(C_G(t)=O(t^{-6})\)。最后的上确界严格为正，因为 \((t-\tau)^2 C_G(t)\) 是严格正且趋零的可微函数，必在一处有负导数。以 \(\tau=1\) 为例，左端就是 \(\liminf X_n p_n^2\)，\(p_n=\mathcal P_n(\infty,\infty,\infty,1)\)。定性正下端已有[#108 (89)](../../2026-12-14/physical-cusp108/QUADRATIC.md)在更大范围的证明。这里的增量是用同一张 \(G\) 给出具体压强乘积和原子系数的不等式。若代入测试函数 \(C_G(t)=c\,t^{-6}\)，只取 \(t=9\tau/5\) 就有 \((2c/3)(5/9)^5\tau^{-6}\) 的下端。并未假定真实聚点恰有这种幂律。
