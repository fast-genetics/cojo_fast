// Stand-in for GCTA's include/Logger.h: same call syntax, prints to stdout.
#ifndef GCTA2_LOGGER_H
#define GCTA2_LOGGER_H
#include <cstdlib>
#include <iostream>
#include <string>

class Logger {
public:
    template <typename T> Logger &operator<<(const T &t) { std::cout << t; return *this; }
    Logger &operator<<(std::ostream &(*manip)(std::ostream &)) { std::cout << manip; return *this; }
    void e(int, const std::string &message, const std::string &title = "") {
        std::cout << (title.empty() ? "Error: " : title + " ") << message << std::endl;
        std::cout << "An error occurs, please check the options or data" << std::endl;
        std::exit(EXIT_FAILURE);
    }
    void w(int, const std::string &message, const std::string &title = "") {
        std::cout << (title.empty() ? "Warning: " : title + " ") << message << std::endl;
    }
    void i(int, const std::string &message, const std::string &title = "") {
        std::cout << (title.empty() ? "" : title + " ") << message << std::endl;
    }
    static Logger *GetLogger() { static Logger l; return &l; }
};
#define LOGGER (*Logger::GetLogger())
#endif
