#include <iostream>

using namespace std;

// класс схемы интегрирования
class Integr_Scheme {
    protected:
        // узлы интегрирования
        vector<double> x;
        // веса
        vector<double> alpha;
    public:
        // типы квадратурных формул
        enum Integr_Scheme_Type {
            Gauss2=1,
            Trap
        };

};

// класс квадратурной формулы на отрезке
class Integr_Scheme_Int : protected Integr_Scheme {
    public:
        // определяем конструктор, который будет формировать объект в зависимости от типа квадратурной формулы
        Integr_Scheme_Int(Integr_Scheme_Type Type);
        // определяем функцию вычисления интегралла
        double Calc_Int(double x_b, double x_e, int Num_S, const function<double(double)> &Func) const;

};

// определелим реализацию класса схемы интегрирования на отрезке

// реализация конструктора
Integr_Scheme_Int::Integr_Scheme_Int(Integr_Scheme_Type Type){
    switch (Type) {
        // схема метода Гаусс-2
        case Integr_Scheme::Gauss2:
            alpha = {1.0, 1.0};
            x = {-1.0 / sqrt(3.0), 1.0 / sqrt(3.0)};
            break;
        // схема метода трапеций
        case Integr_Scheme::Trap:
            alpha = {1.0, 1.0};
            x = {-1.0, 1.0};
            break;
    }
}

// функция рассчета интеграла
double Integr_Scheme_Int::Calc_Int(double x_b, double x_e, int Num_S, const function<double (double)> &Func) const {

    // переменная для хранения результата
    double res = 0.0;

    // начальная точка сегмента
    double x0;

    // шаг на отрезке
    double h = (x_e - x_b) / double(Num_S);

    for (int i = 0; i < Num_S; i++) {
        x0 = x_b + i * h;
        for (int j = 0; j < x.size(); j++) {
            // переход с мастер элемента
            double P = x0 + (1 + x[j]) * h / 2.0;
            res += alpha[j] * Func(P);
        }
    }
    // формируем результат с учетом якобиана на отрезке [-1,1]
    return res * (h / 2.0);
}

int main(int argc, const char *argv[]) {

    // подынтегральная функция
    function<double(double)> f = [](const double x){
                                     return sin(x);
                                 };

    // первообразная функция
    function<double(double)> F = [](const double x){
                                     return -cos(x);
                                 };

    // определяем квадратурную формулу
    Integr_Scheme_Int Q_f(Integr_Scheme::Trap);

    // начало и конец отрезка интегрирования

    double x_b = -0.03;
    double x_e = 0.75;

    // точное значение интегралла

    double I_a = F(x_e) - F(x_b);

    cout << I_a << endl;

    // численное значение интеграла на сетках h,h/2,h/4

    double I_k[3];

    for (int i = 0; i < 3; i++) {

        I_k[i] = Q_f.Calc_Int(x_b, x_e, pow(2, i), f);

        double h = (x_e - x_b) / double(pow(2, i));

        cout << h << " " << fabs(I_a - I_k[i]) << " " << I_k[i] << endl;

    }


}
