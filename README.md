# 高分子ネットワーク生成・リンク入れ替えプログラム (`run_random`) 説明書

周期境界条件の 3次元立方格子（2次元平面格子対応）を生成し、辺の間引き（反応率）・ガウス距離重みづけリンク入れ替え・次数保存シャッフル（ヌルモデル生成）を行って、単純無向グラフと連結性を検証し、次数分布・隣接リスト・エッジリストを出力する Fortran プログラムです。

---

## 1. ファイル構成

| ファイル | 役割 |
|---|---|
| `random_network_mod.f90` | 周期境界 2D/3D 格子生成（辺間引き・連結保証）、ガウス重みリワイヤリング（孤立防止 A案）、次数保存シャッフル（ヌルモデル）、単純グラフ・連結性検証モジュール |
| `adjacency_list_mod.f90` | エッジリストから隣接リストの構築・ソート・表示・ファイル入出力モジュール |
| `laplacian_mod.f90` | グラフラプラシアン行列（$L = D - A$）の構築・出力および LAPACK (`dsyev`) による固有値（降順）計算モジュール |
| `run_random.f90` | コマンドライン引数を受け取り、格子生成・リワイヤリング・ヌルモデル生成・出力を実行するメインプログラム |
| `run_laplacian.f90` | エッジリストを読み込んでグラフラプラシアン行列と全固有値（降順）を計算・保存するメインプログラム |

---

## 2. コンパイル方法（PowerShell）

Fortran は依存関係上、**モジュール（`adjacency_list_mod.f90`, `random_network_mod.f90`）を先に、メインプログラム（`run_random.f90`）を最後に**指定してコンパイルします。

### 基本のコンパイル（普段使い）
```powershell
gfortran -O2 adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
```

### 高速化ビルド（大規模ネットワーク・本番計算用）
```powershell
gfortran -O3 -march=native adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
```

### デバッグ用ビルド（配列範囲外アクセス・警告チェック）
```powershell
gfortran -O0 -g -Wall -Wextra -fcheck=all -fbacktrace adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
```

### 分割コンパイル（変更したファイルのみ再ビルドしたい場合）
```powershell
gfortran -O2 -c adjacency_list_mod.f90
gfortran -O2 -c random_network_mod.f90
gfortran -O2 -c run_random.f90
gfortran -O2 adjacency_list_mod.o random_network_mod.o run_random.o -o run_random.exe
```

### 中間ファイル・実行ファイルの削除
```powershell
Remove-Item *.o, *.mod, run_random.exe -ErrorAction SilentlyContinue
```

---

## 3. コマンドラインオプション一覧 (`run_random.exe`)

```powershell
.\run_random.exe [オプション...]
```
（※互換性のため先頭に `cubic` を付けてもそのまま動作します。境界条件は周期境界固定で、常に孤立頂点なし・連結グラフが保証されます）

### 3.1 格子ネットワーク用オプション

| オプション | 意味 | 既定値 |
|---|---|---|
| `--L <整数>` | `L × L × L` の 3D 立方格子にする（例：`--L 10` で 1000 頂点） | `3` |
| `--size <Lx> <Ly> <Lz>` | 縦・横・高さを個別に指定（`Lz = 1` で 2D 平面格子） | — |
| `--bond-p <小数>` | 格子の辺を残す確率 `0.0〜1.0`（例：`0.8` で反応率 80% の網目） | `1.0`（間引きなし） |

### 3.2 リンク入れ替え・ヌルモデル用オプション

※ リワイヤリング時は、**次数 1 の頂点側を固定端にして孤立頂点を作らない処理（A案）**と、**最終的な連結グラフ（連結成分数 1）の保証**が自動で行われます。

| オプション | 意味 | 既定値 |
|---|---|---|
| `--rewire-p <小数>` | 各辺を確率 `p`（`0.0〜1.0`）で切断し、ガウス距離重みで再接続 | `0.0`（しない） |
| `--rewire-sigma <小数>` | ガウス距離重み $\exp(-r^2/(2\sigma^2))$ の幅 $\sigma > 0$（大きい値で一様ランダムに近づく） | `2.0` |
| `--rewire-max-deg <整数>` | 繋ぎ変え時の最大次数上限 | 格子の最大次数 |
| `--null-swaps <整数>` | 次数保存シャッフル（Double-Edge Swap / ヌルモデル）の回数（`-1` で `100*E` 回） | `0`（しない） |
| `--rewire-seed <整数>` | 繋ぎ変え・シャッフル用の乱数シード | `--seed` から自動設定 |

### 3.3 乱数・画面表示・ファイル出力オプション

| オプション | 意味 | 既定値 |
|---|---|---|
| `--seed <整数>` | 乱数シード（同じ値で同一のネットワークを再現可能） | 現在時刻 |
| `--print-adj <N\|all\|none>` | 画面に表示する隣接リストの頂点数（`0` も `none` と同じ） | `V <= 30` なら全頂点、それ以外は `10` |
| `--print-before` | 繋ぎ変え**前**の隣接リストも画面に表示する | 表示しない |
| `--edge-out <ファイル名\|none>` | エッジリストの保存先（`none` で保存しない） | 3D: `edge_list.txt`、2D平面格子: `edge_list_2D.txt` |
| `--adj-out <ファイル名\|none>` | 隣接リストの保存先（`none` で保存しない） | 3D: `adjacency_list.txt`、2D平面格子: `adjacency_list_2D.txt` |
| `-h` / `--help` / `help` | 使い方の一覧を表示して終了 | — |

---

## 4. よく使う実行例

### 例 1：反応率 80% の 3D 立方格子からガウス重み（$\sigma = 2.0$）で 20% 繋ぎ変える
```powershell
.\run_random.exe --L 10 --bond-p 0.8 --rewire-p 0.2 --seed 42
```

### 例 2：例 1 とまったく同じ次数分布のままコミュニティを壊した「ヌルモデル」を作る
```powershell
.\run_random.exe --L 10 --bond-p 0.8 --rewire-p 0.2 --null-swaps -1 --seed 42 --edge-out edge_null.txt
```

### 例 3：2D 平面格子（最大次数 4）を反応率 80% にして 20% 繋ぎ変える（自動で `edge_list_2D.txt` に出力）
```powershell
.\run_random.exe --size 6 6 1 --bond-p 0.8 --rewire-p 0.2 --seed 42
```

### 例 4：より近距離に絞って繋ぎ変える（$\sigma = 1.2$）
```powershell
.\run_random.exe --L 10 --bond-p 0.8 --rewire-p 0.2 --rewire-sigma 1.2 --seed 42
```

### 例 5：繋ぎ変え時の最大次数上限を 8 まで緩和して試す
```powershell
.\run_random.exe --L 5 --rewire-p 0.2 --rewire-max-deg 8 --seed 42
```

---

## 5. 出力ファイル形式

1. **`edge_list.txt`（エッジリスト）**
   - 1行に1本の辺を `頂点1 頂点2` の形式で出力（計 `E` 行）。
   - Python（`networkx`）や Mathematica などにそのまま読み込めます。
   ```text
   1 2
   1 4
   1 10
   ```

2. **`adjacency_list.txt`（隣接リスト）**
   - 1行に1頂点の次数と隣接頂点番号（昇順）を出力（計 `V` 行）。
   ```text
   vertex 1 (deg=6): 2 3 4 7 10 19
   vertex 2 (deg=6): 1 3 4 5 11 20
   ```

---

## 6. グラフラプラシアン・固有値計算 (`laplacian_mod` / `run_laplacian`)

LAPACK (`dsyev`) を用いて、エッジリストからグラフラプラシアン行列（$L = D - A$）を構築し、全固有値（降順）とグラフラプラシアン行列をファイルへ出力します。

### コンパイル
```powershell
# LAPACK + BLAS でコンパイル
gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -llapack -lblas

# OpenBLAS (マルチスレッド高速版) でコンパイル
gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -lopenblas
```

### 使い方・実行例

```powershell
.\run_laplacian.exe [入力エッジリスト] [固有値出力ファイル] [ラプラシアン出力ファイル]
```
（※省略時の既定値は `edge_list.txt`、`eigenvalues.txt`、`laplacian.txt`。出力先に `none` を指定するとそのファイル出力を省略できます）

```powershell
# 3D: edge_list.txt -> eigenvalues.txt, laplacian.txt
.\run_laplacian.exe

# 2D: ファイル名を指定して出力
.\run_laplacian.exe edge_list_2D.txt eigenvalues_2D.txt laplacian_2D.txt

# 固有値だけ出力 (ラプラシアン出力を省略)
.\run_laplacian.exe edge_list.txt eigenvalues.txt none
```

### 出力ファイル形式

1. **`laplacian.txt`（グラフラプラシアン行列）**
   - $V \times V$ 行列を 1 行につき 1 行分、空白区切りの整数形式で出力（計 `V` 行）。
   - Mathematica では `Import["laplacian.txt", "Table"]`、Python では `np.loadtxt("laplacian.txt")` で読み込めます。
   ```text
   4 0 0 0 0 -1 -1 ...
   0 3 0 0 0 0 0 -1 ...
   ```

2. **`eigenvalues.txt`（固有値一覧・降順）**
   - 1 行に `モード番号 固有値` の形式で、大きい順（`mode 1` = 最大固有値、`mode V` = ゼロ固有値）に出力（計 `V` 行）。
   ```text
   1  1.0093469321658315E+001
   2  1.0079005324041764E+001
   ...
   1000 -9.7699626200400878E-015
   ```
