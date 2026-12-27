#include <iostream>
#include <complex>
#include <vector>
#include <stdexcept>
#include <fstream>
#include <string>
#include <filesystem>
#include <iomanip>
using namespace std;

#define EPS 1e-10
#define PI 3.1415926535897932

// класс для работы с преобразованием Фурье
class DFT {
    public:
        // метод осущетсвления быстрого преобразования Фурье
        void FFT(const vector<complex<double> > &data, vector<complex<double> > &res) {

            int N = data.size();

            // проверяем, что N является степенью двойки
            if (N == 0 || (N & (N - 1)) != 0)
                throw invalid_argument("N не является степенью 2");

            res = data;

            // битовая инверсия индексов для последовательного применения итерации FFT
            for (int i = 1, j = 0; i < N; i++) {

                int bit = N >> 1;

                while (j & bit) {
                    j ^= bit;
                    bit >>= 1;
                }

                j ^= bit;

                if (i < j)
                    swap(res[i], res[j]);
            }

            // последовательное объединение преобразований
            // восстанавливаем вектор компонент после преобразования Фурье
            for (int len = 2; len <= N; len <<= 1) {

                int M = len >> 1;

                double angle = -2.0 * PI / double(len);

                complex<double> exp(cos(angle), sin(angle));

                for (int i = 0; i < N; i += len) {

                    complex<double> w(1.0, 0.0);

                    for (int j = 0; j < M; j++) {

                        complex<double> u = res[i + j];
                        complex<double> v = w * res[i + j + M];

                        res[i + j] = u + v;
                        res[i + j + M] = u - v;

                        w *= exp;
                    }
                }
            }
        }

        // метод осуществления обратного быстрого преобразования Фурье
        void IFFT(const vector<complex<double> > &data, vector<complex<double> > &res) {

            int N = data.size();

            FFT(data, res);

            reverse(res.begin() + 1, res.end());

            for (int i = 0; i < N; i++)
                res[i] /= double(N);
        }

        // метод осуществляения свертки
        void convol(const vector<complex<double> > &vec1, const vector<complex<double> > &vec2,
                    vector<complex<double> > &res){
            int N = vec1.size();
            vector<complex<double> > help(N);
            res.clear(); res.resize(N);

            FFT(vec1, res);
            FFT(vec2, help);

            for (int i = 0; i < N; i++) {
                help[i] *= res[i];
            }

            IFFT(help, res);

        }

};

// класс операторов
class OPRT {
    public:
        // метод оператора сдвига
        void cycl_sh(int k, vector<complex<double> > &data, vector<complex<double> > &res){
            int N = data.size();
            res.clear();
            res.resize(N);
            for (int i = 0; i < N; i++) {
                if (i - k < 0) {
                    res[i] = data[i - k + N];
                }else {
                    res[i] = data[i - k];
                }
            }
        }

        // метод оператора сгущающей выборки
        void dwns_op(int l, vector<complex<double> > &data, vector<complex<double> > &res){
            int val = int(pow(2, l));

            int N = data.size() / val;
            res.clear();
            res.resize(N);
            for (int i = 0; i < N; i++) {
                res[i] = data[i * val];
            }
        }

        // метод оператора разрежающей выборки
        void upss_op(int l, vector<complex<double> > &data, vector<complex<double> > &res){
            int val = int(pow(2, l));

            int N = data.size() * val;
            res.clear();
            res.resize(N);
            for (int i = 0; i < N; i++) {
                if (i % val == 0) {
                    res[i] = data[i / val];
                }else {
                    res[i] = 0;
                }
            }
        }

        // метод оператора скалярного произведение
        complex<double> d_prd(const vector<complex<double> > &vec1, const vector<complex<double> > &vec2){
            int N = vec1.size();
            complex<double> res(0, 0), val;
            for (int i = 0; i < N; i++) {
                val.real(vec2[i].real());
                val.imag(-vec2[i].imag());
                res += vec1[i] * val;
            }
            return res;
        }

};

// класс фаз (анализа и синтеза)
class Way_An {
    private:
        vector<complex<double> >u, v;
        vector<vector<complex<double> > >f, g;
    public:
        // конструктор
        // Count_data - число отсчетов в векторе сигнала, t - тип вэйвлет базиса
        Way_An(int Count_data, int t){
            int N = Count_data;
            u.clear(); u.resize(N);
            v.clear(); v.resize(N);
            switch (t) {
                // Шеннона
                case 2:
                {
                    if (N % 4 != 0) throw invalid_argument("error in complex Shannon Basis: N%4!=0");
                    complex<double> val;
                    u[0] = v[0] = 1.0 / sqrt(2.0);
                    for (int i = 1; i < N; i++) {
                        val.real(sqrt(2.0) / N * cos(PI * i / N) * sin(PI * i / 2.0) / sin(PI * i / N));
                        val.imag(-sqrt(2.0) / N * sin(PI * i / N) * sin(PI * i / 2.0) / sin(PI * i / N));
                        u[i] = val;
                        v[i] = pow(-1, i) * val;
                    }
                    break;
                }

                // Хаара
                case 1:
                {
                    u[0] = v[0] = u[1] = 1.0 / sqrt(2.0);
                    v[1] = -1.0 / sqrt(2.0);
                    for (int i = 2; i < N; i++) {
                        u[i] = {0, 0};
                        v[i] = {0, 0};
                    }
                    break;
                }

                // Добеши D6
                case 3: {
                    if (N < 6 || N % 2 != 0)
                        throw invalid_argument("Error in Daubechies D6 Basis");

                    double a = 1.0 - sqrt(10.0);
                    double b = 1.0 + sqrt(10.0);
                    double c = sqrt(5.0 + 2.0 * sqrt(10.0));
                    double k = sqrt(2.0) / 32.0;

                    u[0] = k * (b + c);
                    u[1] = k * (2 * a + 3 * b + 3 * c);
                    u[2] = k * (6 * a + 4 * b + 2 * c);
                    u[3] = k * (6 * a + 4 * b - 2 * c);
                    u[4] = k * (2 * a + 3 * b - 3 * c);
                    u[5] = k * (b - c);

                    v[0] = -u[1];
                    v[1] = u[0];
                    v[N - 4] = -u[5];
                    v[N - 3] = u[4];
                    v[N - 2] = -u[3];
                    v[N - 1] = u[2];

                    break;
                }

            }

        }

    private:
        // построение вэйвлет фильтров
        void Way_Fil_Sys(int stg){
            OPRT op;
            int N = u.size();
            vector<vector<complex<double> > > u_filt(stg), v_filt(stg);
            u_filt[0] = u;
            v_filt[0] = v;

            for (int i = 1; i < stg; i++) {
                int cnt_elem = N / int(pow(2, i));

                u_filt[i].resize(cnt_elem);
                v_filt[i].resize(cnt_elem);

                for (int j = 0; j < cnt_elem; j++) {
                    int m_ind = int(pow(2, i));
                    for (int k = 0; k < m_ind; k++) {
                        u_filt[i][j] += u_filt[0][j + k * N / m_ind];
                        v_filt[i][j] += v_filt[0][j + k * N / m_ind];
                    }
                }
            }
            DFT DFT;

            vector<complex<double> > U_u, U_v;
            f.resize(stg); g.resize(stg);
            f[0] = v_filt[0];
            g[0] = u_filt[0];
            for (int i = 1; i < stg; i++) {
                op.upss_op(i, u_filt[i], U_u);
                op.upss_op(i, v_filt[i], U_v);

                DFT.convol(g[i - 1], U_v, f[i]);
                DFT.convol(g[i - 1], U_u, g[i]);
            }

        }

        // метод построения вэйвлет базиса для iй стадии
        void Way_Bas(int stg, vector<vector<complex<double> > > &Psi, vector<vector<complex<double> > > &Fi){
            OPRT op;
            int cnt_data = u.size();
            int cnt_bas_elem = cnt_data / int(pow(2, stg));

            if (g.size() < stg) Way_Fil_Sys(stg + 1);

            Psi.resize(cnt_bas_elem);
            Fi.resize(cnt_bas_elem);

            for (int i = 0; i < cnt_bas_elem; i++) {
                int ind = int(pow(2, stg)) * i;
                op.cycl_sh(ind, f[stg - 1], Psi[i]);
                op.cycl_sh(ind, g[stg - 1], Fi[i]);
            }
        }

    public:
        // метод осуществления стадии анализа
        void An_Ph(int stg, const vector<complex<double> > &data, vector<complex<double> > &k_Psi,
                   vector<complex<double> > &k_Fi){
            OPRT op;
            vector<vector<complex<double> > > Psi, Fi;

            Way_Bas(stg, Psi, Fi);
            int cnt_bas_elem = Psi.size();
            for (int bas = 0; bas < cnt_bas_elem; bas++) {
                k_Psi.push_back(op.d_prd(data, Psi[bas]));
                k_Fi.push_back(op.d_prd(data, Fi[bas]));
            }
        }

        // метод осуществления стадии синтеза
        void Sy_Ph(int stg, const vector<complex<double> > &k_Psi, const vector<complex<double> > &k_Fi,
                   vector<complex<double> > &P, vector<complex<double> > &Q, vector<complex<double> > &Rec){
            vector<vector<complex<double> > > Psi, Fi;

            Way_Bas(stg, Psi, Fi);
            int cnt_bas_elem = Psi.size();
            int cnt_data = u.size();

            for (int data_index = 0; data_index < cnt_data; data_index++) {
                complex<double> P_stg(0, 0), Q_stg(0, 0);
                for (int bas = 0; bas < cnt_bas_elem; bas++) {
                    P_stg += k_Fi[bas] * Fi[bas][data_index];
                    Q_stg += k_Psi[bas] * Psi[bas][data_index];
                }
                P.push_back(P_stg);
                Q.push_back(Q_stg);
                Rec.push_back(P[data_index] + Q[data_index]);
            }
        }

};

int main(int argc, const char *argv[]) {

    auto path = std::filesystem::path(__FILE__).parent_path();
    // Вариант 3
    int n = 10;
    int N = int(pow(2, n));

    double A = 2.05;
    double B = 0.18;
    int w1 = 2;
    int w2 = 188;
    double phi = PI / 6.0;


    vector<complex<double> > data(N);

    double signal;
    // пункт 2
    // задаем 2^10 отсчетов кусочно-постоянного сигнала
    for (int i = 0; i < N; i++) {

        if ((i >= 0 && i < (N / 4)) || (i > (N / 2) && i <= (3 * N / 4))) {
            signal = 0;
        }else {
            signal = A + B * cos(2.0 * PI * w2 * i / N);
        }

        data[i] = complex<double>(signal, 0.0);
    }

    ofstream file(path / "main.csv");
    file << setprecision(15);
    file << "i;data\n";

    for (int i = 0; i < data.size(); i++) {
        file << i << ";"
             << data[i].real() << "\n";
    }

    file.close();

    // пункт 3
    // формируем графики для последующего анализа

    vector<string> name = {"Haar", "Shannon", "Dobeshi"};

    for (int i = 1; i < 4; i++) {

        Way_An wave(N, i);

        ofstream file(path / (name[i - 1] + ".csv"));
        file << setprecision(15);
        file << "Stage;Type;k;Index;Real;Imag\n";

        for (int stg = 1; stg <= 4; stg++) {

            vector<complex<double> > k_Psi, k_Fi;

            // вычисляем скалярные произведения
            wave.An_Ph(stg, data, k_Psi, k_Fi);

            // вч-коэффициенты каждого этапа
            for (size_t k = 0; k < k_Psi.size(); k++) {

                file << stg << ";"
                     << "Psi" << ";"
                     << k << ";"
                     << (1 << stg) * k << ";"
                     << (abs(k_Psi[k].real()) < EPS ? 0.0 : k_Psi[k].real()) << ";"
                    << (abs(k_Psi[k].imag()) < EPS ? 0.0 : k_Psi[k].imag()) << "\n";
            }

            // нч-коэффициенты только четвёртого этапа±
            if (stg == 4) {

                for (size_t k = 0; k < k_Fi.size(); k++) {

                    file << stg << ";"
                         << "Fi" << ";"
                         << k << ";"
                         << (1 << stg) * k << ";"
                         << (abs(k_Fi[k].real()) < EPS ? 0.0 : k_Fi[k].real()) << ";"
                         << (abs(k_Fi[k].imag()) < EPS ? 0.0 : k_Fi[k].imag()) << "\n";
                }
            }
        }

        file.close();
    }

    // пункт 4
    // частичное восстановление сигнала
    for (int t = 1; t <= 3; t++) {

        Way_An wave(N, t);

        ofstream file(path / (name[t - 1] + "_recovery.csv"));
        file << setprecision(15);
        file << "Stage;Index;Original;Real;Imag\n";

        for (int stg = 1; stg <= 3; stg++) {

            vector<complex<double> > k_Psi, k_Fi;
            vector<complex<double> > P, Q, Rec;

            wave.An_Ph(stg, data, k_Psi, k_Fi);

            wave.Sy_Ph(stg, k_Psi, k_Fi, P, Q, Rec);

            // формируем записи о частичном восстановлении
            for (size_t i = 0; i < P.size(); i++) {
                
                file << stg << ";"
                << i << ";"
                << data[i].real() << ";"
                << (abs(P[i].real()) < EPS ? 0.0 : P[i].real()) << ";"
                << (abs(P[i].imag()) < EPS ? 0.0 : P[i].imag()) << "\n";
            }
        }

        file.close();
    }

    // пункт 5
    // решение задачи о фильтрации
    for (int t = 1; t <= 3; t++) {

        Way_An wave(N, t);

        ofstream file(path / (name[t - 1] + "_recovery_filt.csv"));
        file << setprecision(15);
        file << "Stage;Index;Original;Real;Imag\n";

        vector<complex<double> > k_Psi, k_Fi;
        vector<complex<double> > P, Q, Rec;

        wave.An_Ph(2, data, k_Psi, k_Fi);

        for (int i = 0; i < k_Psi.size(); i++) {
            k_Psi[i] = {0, 0};
        }

        wave.Sy_Ph(2, k_Psi, k_Fi, P, Q, Rec);

        for (size_t i = 0; i < P.size(); i++) {

            file << 2 << ";"
                 << i << ";"
                 << data[i].real() << ";"
            << (abs(Rec[i].real()) < EPS ? 0.0 : Rec[i].real()) << ";"
            << (abs(Rec[i].imag()) < EPS ? 0.0 : Rec[i].imag()) << "\n";
        }


        file.close();


    }
    // пункт 6
    // построение отсчетов непрерывного сигнала
    vector<complex<double> > signal_one(N);
    vector<complex<double> > signal_two(N);
    vector<complex<double> > data_two(N);

    for (int i = 0; i < N; i++) {

        double signal_one = A * cos(2.0 * PI * w1 * i / N + phi);
        double signal_two = B * cos(2.0 * PI * w2 * i / N);

        data_two[i] = complex<double>(signal_one + signal_two, 0.0);
    }


    // пункт 7
    // анализ для задачи о фильтрации
    for (int t = 1; t <= 3; t++) {

        Way_An wave(N, t);

        ofstream file(path / (name[t - 1] + "_recovery_new.csv"));
        file << setprecision(15);
        file << "Stage;Index;Original;Real;Imag\n";

        for (int stg = 1; stg <= 3; stg++) {

            vector<complex<double> > k_Psi, k_Fi;
            vector<complex<double> > P, Q, Rec;

            wave.An_Ph(stg, data_two, k_Psi, k_Fi);

            wave.Sy_Ph(stg, k_Psi, k_Fi, P, Q, Rec);

            // формируем записи о частичном восстановлении
            for (size_t i = 0; i < P.size(); i++) {
                
                file << stg << ";"
                << i << ";"
                << data_two[i].real() << ";"
                << (abs(P[i].real()) < EPS ? 0.0 : P[i].real()) << ";"
                << (abs(P[i].imag()) < EPS ? 0.0 : P[i].imag()) << "\n";
            }
        }

        file.close();
    }
    return EXIT_SUCCESS;
}
