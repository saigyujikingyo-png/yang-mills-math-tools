# 普通热迹上端可以严格超过线性

沿用 [SUPPORT](SUPPORT.md) 的同一群、同一调参历史、同一原提取顺序。假定一列实表上存在
\[
 m=T/s\to\infty,\quad
 \mathscr Z(s;T,T,T)\le mH,\quad H\to\infty,\qquad
 H^8(\log H)^6=o(\log m).                                      \tag{18}
\]
则原提取的指定支撑相有**共同正质量间隙**。例如任意固定 \(\alpha<1/8\) 均可用 \(H=(\log m)^\alpha\)（若 \(\alpha\le0\) 则可先放宽）。普通纯度下端 \(1/(mH)\) 也足够。没有对实际大裸参数轨道证明 (18)。

## 1　放大空间，保持误差远低于所需的单个热权

仍用每次的 \(T=1\)，令
\[
 \begin{gathered}
  L=4096H,\quad t_0=j^3,\quad j=\lceil H^2(\log H)^2\rceil,\quad
  D=\sqrt{2^{15} L t_0},\quad \eta=D/(128 t_0),\\
  G=D^3\eta,\quad F=\sqrt{(\log m)/G},\qquad r=D^3 F .
 \end{gathered}                                                  \tag{19}
\]
这里 \(G=2^{23} L^2 t_0\to\infty,\ G=o(\log m)\)。故
\[
 F\to\infty,\quad G\ll r\eta=o(\log m),\qquad
     64L/D=\eta/4,\qquad r/D^3\to\infty .                       \tag{20}
\]
其中 \(G/(r\eta)=1/F\)。取任意实空间 \(\mathbf X=(X,Y,Z)\in[D,8D]^3\)。全部形状及时间倍率仍为对数幂。特别地 (7)–(11) 的归一误差 \(\varepsilon_m\) 小于任意固定倍数 \(r\eta\) 的负指数。不能只用一个趋于零而没有速度的误差。

由 (8) 先缩 \(Y\) 再缩 \(Z\)，在 \(n_x\ne0,\ n_y=n_z=0\) 上得
\[
 \begin{split}
 W_{\mathbf X}(r;n_x\ne0,\ n_y=n_z=0)
 &\le W_{(X,1,1)}(rYZ;n_x\ne0)+O(\varepsilon_m)\\
 &\le 2 W_{\mathbf 1}(rYZ/(2X);n_x\ne0)+O(\varepsilon_m)\\
 &\le 2H e^{1-8r\eta}+O(\varepsilon_m).                        \tag{21}
 \end{split}
\]
第二式由 (3)，第三式由 (14) 和 \(YZ/(2X)\ge D/16\)。注意这些指数用的是两根**标记为零的旁观边**放大以后的实际热时间。

## 2　其余方向的数目

在 \(\mathbf X\) 上保留 \(E_i\le m\eta\)，由 (3) 回到单位盒时 \(E_i\le C_3 m G\) 对绝对常数 \(C_3\) 成立。由 (5) 每种二维投影的方向不超过 \(\exp(O(G))\)，每个斜率的分子分母至多 \(m^{o(1)}\)。窗外热权除以 \(m\) 至多 \(2H e^{-r\eta/2}\)，用 (3) 的半时间即可。

先对 \(n_y/n_x\) 的这些斜率分别用 (10)，再对 \(n_y=0\) 时 \(n_z/n_x\) 的相应斜率用 (11)，交换 \(y,z\)。两次都先把过窗外尾单列。因此
\[
      W_{\mathbf X}(r;n_x\ne0)
       \le \exp(O(G))\big(2H e^{-r\eta/2}
           +2H e^{1-8r\eta}+O(\varepsilon_m)\big)
       \le e^{-r\eta/3} .                                      \tag{22}
\]
同一条真实热权可能进入很多个上端，已经计入 \(\exp(O(G))\)。这里恰需 \(F\to\infty\)。

假如某个 \(n_x\ne0,\ E_i\le 2mL/D\)，则如 (14) 的证明，对 \(Y m/(32r)<q\le Y m/(2r)\) 有一枚素数不整除 \(n_x\)，可沿 \(Y\) 用方向热权，得到
\[
       W_{\mathbf X}(r;n_x\ne0)
       \ge \frac{Y}{64r}\exp[-64rL/D]
       = \frac{Y}{64r}\, e^{-r\eta/4}.
\]
它严格大于 (22)，因为 \(\log r=o(r\eta)\)。轮换三轴。至此所有 \(E_i\le 2mL/D\) 的实际标记均为零。

## 3　零动量数量及回传

在全零标记上沿三根轴次第用 (8)。沿所用实支对应，有
\[
  \frac1m\sum_{\mathbf n_i=0}
      |e^{-r E_i(\mathbf X)/m}-e^{-rXYZ E_i(\mathbf1)/m}|
                                       \le O(\varepsilon_m).       \tag{23}
\]
每次额外的时间倍率均乘以被除掉的空间长度。若原项 \(E_i(\mathbf X)\le 2mL/D\)，而 \(XYZ E_i(\mathbf1)> 4mL/D\)，每项差至少 \(\tfrac12 e^{-2rL/D}\)。这种例外的数目至多 \(O(m\varepsilon_m e^{2rL/D})=o(m)\)。其余项满足 \(E_i(\mathbf1)/m\le4 L/D^4\)，用最初的短热迹可知总数至多 \(mH e^{4L/D^4}\)。所以足够大时全体 \(E_i(\mathbf X)\le 2mL/D\) 不足 \(2mH\) 个。

令 \(h=\lceil3mH\rceil,\ k=h-1\)。在实空间 \([D,8D]^3\) 上，热时长 \(D\) 时来自 \(i>k\) 的整尾及任一半平移差均至多
\[
                     4mH e^{-m L}< e^{-112 h}.                 \tag{24}
\]
确实由 (3) 在 \(D/2\) 时有上端 \(2mH\)，余下 \(D/2\) 只对 \(E_i>2mL/D\) 收费。所有估计都是对该实形状盒的一致上端。故[第 88 轮 CUBIC (52)](../physical-scale88/CUBIC.md) 给
\[
                \Delta_\xi\ge 16h/(DT)\ge48H/(Ds)
                         \quad\text{对每个支撑相 }\xi .            \tag{25}
\]
只取其中一个充分大的有限 \(m\)，固定相应 \(T,D,h\) 后回传。没有把 (25) 的右端沿整列再取极限。此结论只要求存在一列可选的实表；若对同一原提取的所有支撑相不能取得共同正隙，则没有这样的列。
