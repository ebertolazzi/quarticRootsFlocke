# frozen_string_literal: true

require 'etc'
require 'fileutils'
require 'rake/clean'

# Maximum number of parallel compile jobs. GCC/MSVC can need a couple of GB per
# C++20 translation unit, and an over-subscribed build is a classic source of
# compiler crashes. PINS_MAX_CORE (or JOBS) caps it; 16 by default.
def pins_jobs
  cap = ENV['PINS_MAX_CORE'].to_i
  cap = 16 if cap <= 0
  n = ENV['JOBS'].to_i
  n = Etc.nprocessors if n <= 0
  [n, cap].min
end


begin
  require 'colorize'
rescue LoadError
  class String
    def red
      self
    end

    def green
      self
    end

    def yellow
      self
    end
  end
end

config_files = [
  File.expand_path('../Rakefile_configure.rb', __dir__),
  File.expand_path('../../Rakefile_configure.rb', __dir__)
]

if (config = config_files.find { |path| File.exist?(path) })
  require config
end

$compile_debug = defined?(COMPILE_DEBUG) ? COMPILE_DEBUG : false
$compile_dynamic = defined?(COMPILE_DYNAMIC) ? COMPILE_DYNAMIC : false
$compile_executable = defined?(COMPILE_EXECUTABLE) ? COMPILE_EXECUTABLE : true

# MSYS2 non si riconosce dal solo RUBY_PLATFORM: a seconda del pacchetto ruby
# vale "x86_64-pc-msys", "x64-mingw-ucrt" o "x86_64-w64-mingw32", e in qualche
# installazione contiene "linux", nel qual caso il ramo /linux|cygwin/ scattava
# per primo e la build si dichiarava Linux pur usando il toolchain MinGW.
# MSYSTEM e' esportata da MSYS2 in ogni sua shell, quindi la si guarda prima;
# MSYSTEM=MSYS e' la shell POSIX e NON va trattata come MinGW.
$os = if %w(UCRT64 MINGW64 MINGW32 CLANG64 CLANG32 CLANGARM64).include?(ENV['MSYSTEM'].to_s.upcase) then :mingw
      else
        case RUBY_PLATFORM
        when /darwin/       then :mac
        when /msys/         then :mingw
        when /linux|cygwin/ then :linux
        else                     :win
        end
      end

$build_type = $compile_debug ? 'Debug' : 'Release'

$enable_hq = defined?(COMPILE_ARBITRARY_PRECISION) ? COMPILE_ARBITRARY_PRECISION : false

BASE_BUILD_OPTIONS = [
  "-DCMAKE_BUILD_TYPE=#{$build_type}",
  "-DQRF_BUILD_SHARED=#{$compile_dynamic ? 'ON' : 'OFF'}",
  "-DQRF_ENABLE_ARBITRARY_PRECISION=#{$enable_hq ? 'ON' : 'OFF'}"
].freeze

def cmake_options(enable_tests:)
  (BASE_BUILD_OPTIONS + [
    "-DQRF_ENABLE_TESTS=#{enable_tests ? 'ON' : 'OFF'}"
  ]).join(' ')
end

$parallel = if $os == :win
              ''
            else
              "--parallel #{pins_jobs}"
            end

def in_dir(path)
  FileUtils.mkdir_p(path)
  Dir.chdir(path) { yield }
end

def configure_and_build(enable_tests: false, target: 'install')
  in_dir('build') do
    target_opt = target ? "--target #{target}" : ''
    sh "cmake -G Ninja #{cmake_options(enable_tests: enable_tests)} .."
    sh "cmake --build . --config #{$build_type} #{target_opt} #{$parallel}"
  end
end

def build_and_run_tests
  configure_and_build(enable_tests: true, target: nil)
  Dir.chdir('build') { sh "ctest -C #{$build_type} --output-on-failure" }
end

desc 'Default task: build'
task default: :build

desc 'Build with CMake/Ninja'
task :build do
  puts "Build (#{$os})".green

  configure_and_build(enable_tests: false, target: 'install')
end

desc 'Build tests and run CTest'
task :test do
  build_and_run_tests
end

desc 'Build tests and run CTest'
task :run do
  build_and_run_tests
end

desc 'Clean build artifacts'
task :clean do
  FileUtils.rm_rf(%w[build lib bin])
end

desc 'Generate compile_commands.json and run cppcheck'
task :cppcheck do
  FileUtils.rm_rf('build')
  in_dir('build') do
    sh 'cmake -DCMAKE_EXPORT_COMPILE_COMMANDS=ON ..'
    sh 'cppcheck --project=compile_commands.json'
  end
end

desc 'Run CPack from build/'
task :cpack do
  Dir.chdir('build') do
    sh 'cpack -C CPackConfig.cmake'
    sh 'cpack -C CPackSourceConfig.cmake'
  end
end

# ----------------------------------------------------------------------------
# Documentation (doc_generate/: Doxygen -> doxysphinx -> Sphinx, see
# doc_generate/README-DOC.md). The tools come from the conda environment
# `doxygen-doc` (doc_generate/doxygen-doc-env.yml); DOC_CONDA_ENV overrides its
# name. If doxysphinx is already on PATH (environment active) it is used
# directly.
# ----------------------------------------------------------------------------
PROJECT_ROOT  = __dir__
DOC_DIR       = File.join(PROJECT_ROOT, 'doc_generate')
DOC_BUILD_DIR = File.join(DOC_DIR, 'build')
DOC_HTML_DIR  = File.join(DOC_BUILD_DIR, 'html')
DOC_SITE_DIR  = File.join(PROJECT_ROOT, 'docs')

def tool_on_path?(name)
  ENV.fetch('PATH', '').split(File::PATH_SEPARATOR).any? do |dir|
    exe = File.join(dir, name)
    File.file?(exe) && File.executable?(exe)
  end
end

def doc_make_command
  make = ['make', 'html', "BUILD_DIR=#{DOC_BUILD_DIR}"]
  return make if tool_on_path?('doxysphinx')

  conda = ENV['CONDA_EXE']
  conda = 'conda' if conda.nil? || conda.empty?
  env   = ENV.fetch('DOC_CONDA_ENV', 'doxygen-doc')
  [conda, 'run', '--no-capture-output', '-n', env, *make]
end

def doc_warning_count(log)
  return 0 unless File.exist?(log)

  File.readlines(log).count { |l| l.include?('warning:') }
end

desc 'build the documentation (Doxygen + doxysphinx + Sphinx) in doc_generate/build/html'
task :doc do
  abort 'doxygen not found: install it (e.g. brew install doxygen) and retry'.red unless tool_on_path?('doxygen')
  Dir.chdir(DOC_DIR) { sh(*doc_make_command) }
  index = File.join(DOC_HTML_DIR, 'index.html')
  abort "Sphinx produced no #{index}".red unless File.exist?(index)
  n = doc_warning_count(File.join(DOC_DIR, 'doxygen_warnings.log'))
  puts "doxygen_warnings.log: #{n} warning(s)".send(n.zero? ? :green : :yellow)
  puts "Documentation: #{index}".green
end

desc 'build the documentation and copy it into docs/ (published web pages)'
task doc_install: :doc do
  FileUtils.mkdir_p(DOC_SITE_DIR)
  # replace the old site, keeping .nojekyll (needed by GitHub Pages)
  Dir.children(DOC_SITE_DIR).each do |entry|
    next if entry == '.nojekyll'

    FileUtils.rm_rf(File.join(DOC_SITE_DIR, entry))
  end
  FileUtils.cp_r(File.join(DOC_HTML_DIR, '.'), DOC_SITE_DIR)
  FileUtils.touch(File.join(DOC_SITE_DIR, '.nojekyll'))
  puts "Documentation updated in #{DOC_SITE_DIR}".green
end

desc 'remove the generated documentation in doc_generate/ (docs/ is left alone)'
task :doc_clean do
  %w[build doxygen].each { |d| FileUtils.rm_rf(File.join(DOC_DIR, d)) }
end

task build_osx: :build
task build_linux: :build
task build_mingw: :build
task build_win: :build
task clean_osx: :clean
task clean_linux: :clean
task clean_mingw: :clean
task clean_win: :clean
