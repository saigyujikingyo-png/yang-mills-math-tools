# 整段作用偏移的上端

2026-12-17，TD167–180。沿 [TD15–25](ENERGY.md)。本页无需 \(m=O(v_0)\) 或 \(R_c=O(1)\)。先区分三种路径。

* \(U_t\) 是原单份平稳辅助扩散，\(0\le t\le m\)。
* \(U_i^\diamond\) 是真实双份 \(T^m\) 中的第一份，\(i\) 取 [TD36–37](CONTACT.md) 的所有预定分批端点，包括首末。记总批数 \(N_b\le C m\)。
* \(X_t\) 是 [TD85](LINES.md) 单条确定性试验线，\(0\le t\le1\)。其起点仍按原律。

## 1　单个时刻与连续试验线

对任意单份列 \(a\) 置 \(p=p_a(m)\)，\(g=(1+mH)^{-1}a\)。有
\[
       \|a-g\|^2+m\|Dg\|^2=\langle a,R_m(H)a\rangle\le p .
       \tag{TD167}
\]
扩散及真实批端点上，分别按 PC73 的增量证明及 TD36–37 的增量证明，对 \(g\) 得
\[
 E\sup_{0\le t\le m}|g(U_t)-g(U_0)|^2+
 E\max_{0\le i\le N_b}|g(U_i^\diamond)-g(U_0^\diamond)|^2
                       \le C p .\tag{TD168}
\]
对扩散先在光滑函数上作，所用的 \(y\) 及其预解式即为光滑函数。一般型域可取准连续版本，或只对有限时刻取最大并以二范逼近。在 TD85 线上
\[
 E\sup_{t\le1}|g(X_t)-g(X_0)|^2
  \le 2m E\int_0^1 |Dg(X_t)|^2dt\le C p ,
  \tag{TD169}
\]
因为逐线 \(\int |W|^2\le2\)。因此对上述任一路径 \(Z\) 在任何预定时刻 \(t\)，
\[
 E|a(Z_t)-a(Z_0)|^2\le C p_a(m) .\tag{TD170}
\]
末两项用平稳性或 \(j_t\) 的上端。对线段 \([t,t+s]\subset[0,1]\)，同证可取 \(g=(1+msH)^{-1}a\)，得到 \(C p_a(ms)\)。这一步不依赖符号选择，符号固定时对原律的 \(a\) 成立。

取 \(a=y=Y/\sqrt B\)。沿符号线，\(E\int_0^1|\dot y|^2dt\le C m d_*\) 由 TD21 或 TT69 对 \(b=\sigma_A\) 直接给出。对 \(z=y(X_t)-y(X_0)\)，从 \(z(0)=0\) 积分 \(2z\dot z\)，由 TD170 和 TD20、
\[
 \boxed{\quad
 E\sup_{t\le1}|y(X_t)-y(X_0)|^2
       \le C\sqrt{Q_y m d_*}.
 \quad}\tag{TD171}
\]
故令
\[
        \delta_y=\frac{Q_y}{m d_*}
             \le C\min\{1,(1+L^2d_*)\mathcal L_m\} ,
 \tag{TD172}
\]
有 \(E\sup_{t\le1}|Y(X_t)-Y(X_0)|^2/(m Vd_*)\le C\sqrt{\delta_y}\)。沿 \(\delta_y\to0\)，极大允许量级的往返在所有这些试验线上被排除，包含按 TD101 有界改权的线。若同时 \(\Delta\to0\)，在 TD101 改权下任意固定幅度的线也渐消，由 TD88 取常数近似即可。剩下的行程只能在两个尺度之间，且相对速度发散。

## 2　真实整批的鞅增量有条件高斯上端

两份的各自 \(Y\) 在角向批中恒定。中央批中，对各根将六钉合向量长度记为 \(r\in[0,6]\)，六面半迹和为 \(s\cdot U_e\)，定义
\[
        z_e=\beta(r-s\cdot U_e),\qquad
                  t_e=z_e(U)+z_e(Z).
        \tag{TD173}
\]
若 \(r=0\) 则 \(z_e=0\)。其余情况下给定该批外部，令 \(A=\beta r\)，将合向量转至第一坐标，变量 \(v=1-(s/r)\cdot U_e\) 的条件密度正比于
\(e^{-A v}\sqrt{v(2-v)}{\bf1}_{0<v<2}\)，\(z_e=A v\)。故
\[
        E(e^{z_e/2}\mid\text{外部})\le C,\qquad
              0\le t_e\le24\beta . \tag{TD174}
\]
确实 \(A\ge1\) 时分母取 \([0,1/A]\) 得下端 \(c A^{-3/2}\)，分子放到正半轴用 \(\sqrt{2v}\) 也为 \(O(A^{-3/2})\)。\(A<1\) 时逐点有界。各对在给外部后独立，\(\#\mathcal B\le C B\)。由有界独立变量的 Hoeffding 界，
\[
 \Pr\left\{\sum_{e\in\mathcal B} t_e^2>C_2 B\right\}
                          \le C e^{-c B/\beta^4}
 \tag{TD175}
\]
对每个确定的中央批成立。取固定 \(C_2\) 足够大，用 TD174 的二阶矩和区间长度 \(O(\beta^2)\)。各 \(t_e\) 在该批内精确保持，故 TD175 的好事件是本批正反两向都可预先读的事件。

在 TD37 的正、反鞅差上都乘这个好事件的指示。给外部及各 \(t_e\)，\(y\) 的随机部分是各 \(z_e/\sqrt B\) 之和，因为同色不共面。每对取值区间长度至多 \(t_e/\sqrt B\)。用独立性和中心化有界变量的指数界，所得正、反两列鞅差均满足
\[
          E[\exp(\theta D_i)\mid\text{过去}]
                              \le e^{C\theta^2}\quad(\theta\in\mathbb R).
          \tag{TD176}
\]
反向使用反序的过去。每个区间的正向鞅最大尾由指数超鞅及优化 \(\theta\) 得到，反向取同区间反序。除了任何一批违反 TD175 的事件，真实增量就是两列之差。全程例外概率至多
\(C m e^{-cB/\beta^4}\le C e^{-c' B/\beta^4}\)，用 \(\log m=O(\sqrt\beta L^3)\) 及 \(\beta=O(\log L)\)。故对任何确定的 \(s\ge1\) 批长区间，实际 \(y\) 从左端的最大增量绝对值超过 \(z>0\) 且没有全程例外，概率至多
\[
                       C e^{-c z^2/s}. \tag{TD177}
\]
这里保护的是**每一对的**和，若只给一色总和，各对重抽不再条件独立。

## 3　真正的路径最大值

对连续扩散，用 [TD75](MARK.md) 的 \(\bar y\)，有 \(|D\bar y|\le C\)。按 PC73 的双向鞅分解，在长 \(s\) 段上各自二次变差至多 \(Cs\)，故也有 TD177。在全部整数时刻由 SH34 排除 \(Y>A_0B/2\)，再在每一单位段用 TD177 排除 \(\bar y\) 增量达到 \(A_0\sqrt B/2\)，则按连续性 \(\bar y=y\) 全程。所弃概率至多 \(C m e^{-c B}\)。所有路径原 \(y\) 都有 \(C\beta\sqrt B\) 的逐场上端，以下可将全部例外平方贡献并入 \(C e^{-c B/\beta^4}\)。

对任意整数 \(1\le N\le m\)，把原时间区间分成 \(N\) 个尽量等长段，批次按整轮切。网点处逐项用 TD170 及 TD20，总计 \(C N Q_y\)。段内最大量用 TD177 取并再积分，费用 \(C(m/N)\log(2N)\)。因此
\[
 \boxed{\begin{split}
 &\frac{E\sup_{0\le t\le m}|Y(U_t)-Y(U_0)|^2+
             E\max_{i\le N_b}|Y(U_i^\diamond)-Y(U_0^\diamond)|^2}
                    {m V d_*}\\
 &\qquad\quad\le C\left[N\delta_y+
             \frac{\log(2N)}{N d_*}\right]+C e^{-c B/\beta^4}.
 \end{split}}\tag{TD178}
\]
从而
\[
         \delta_y\beta^{3/2}\log(2+\beta)\to0
          \quad\Longrightarrow\quad
                 \text{TD178 左边趋零} . \tag{TD179}
\]
例如取 \(N\) 为 \(\beta^{3/2}\log(2+\beta)\) 乘一个充分慢增长的因子，仍小于 \(m\)。由 TD172，一个只用实际损失的充分条件为
\[
                       L^2\log(2+\beta)\,\mathcal L_m\to0 .
                       \tag{TD180}
\]
TD171 和 TD178 的上确界都在期望里面。TD180 比 TD15 中只读指定时刻的条件强。两者都只排除 \(Y\) 的 \(\sqrt{m V d_*}\) 量级偏移，未将行程压到固定的 \(\sqrt V\) 窗内。
