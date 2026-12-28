#pragma once
#include <pthread.h>
#include <vector>

struct Task;
using Work = void (*)(const Task&, int, int);

class Team {
public:
    explicit Team(int p);
    ~Team();
    bool ready() const;
    void run(Work work, const Task& task, int first, int end);

private:
    struct Worker {
        Team* team;
        int id;
        pthread_t thread;
    };
    std::vector<Worker> workers;
    int created = 0;
    pthread_mutex_t mutex = PTHREAD_MUTEX_INITIALIZER;
    pthread_cond_t start = PTHREAD_COND_INITIALIZER;
    pthread_cond_t done = PTHREAD_COND_INITIALIZER;
    int generation = 0, finished = 0;
    bool stop = false;

    Work work = nullptr;
    const Task* task = nullptr;
    int first = 0, end = 0;

    static void* worker(void* arg);
    void part(int id);
};
